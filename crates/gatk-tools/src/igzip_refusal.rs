//! What igzip, GATK's default inflater, says of a damaged deflate stream.
//!
//! The port inflates with another library, whose error does not say what was wrong, and which stops
//! at the size a block declares where igzip goes on. GKL gives igzip's return code words of its own
//! (`IntelInflater`), so the stream of a block whose checksum is wrong is walked again here, to find
//! whether igzip refuses it and with which of the three.

const BLOCK: &str = "Invalid deflate block found.";
const SYMBOL: &str = "Invalid deflate symbol found.";
const LOOKBACK: &str = "Invalid lookback distance found.";

struct Bits<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl Bits<'_> {
    fn take(&mut self, count: u32) -> Option<usize> {
        (0..count).try_fold(0, |value, shift| {
            let byte = self.bytes.get(self.at / 8)?;
            let bit = usize::from(byte >> (self.at % 8) & 1);
            self.at += 1;
            Some(value | bit << shift)
        })
    }
}

/// `Err` holds the words of a refusal, and none where the stream is over.
type Step<T> = Result<T, Option<&'static str>>;

/// A canonical code: how many symbols each length has, and the symbols in order.
struct Code {
    counts: [i32; 16],
    symbols: Vec<usize>,
}

impl Code {
    /// `None` for more codes than their lengths leave room for.
    fn new(lengths: &[usize]) -> Option<Code> {
        let mut counts = [0; 16];
        lengths.iter().for_each(|&length| counts[length] += 1);
        counts[0] = 0;
        let left = (1..16).try_fold(1i32, |left, length| {
            Some(2 * left - counts[length]).filter(|left| *left >= 0)
        });
        left?;
        let mut symbols: Vec<usize> = (0..lengths.len()).filter(|&at| lengths[at] > 0).collect();
        symbols.sort_by_key(|&at| lengths[at]);
        Some(Code { counts, symbols })
    }

    /// The next symbol, unless the bits are no code's.
    fn next(&self, bits: &mut Bits<'_>) -> Step<usize> {
        let (mut code, mut first, mut index) = (0, 0, 0);
        for length in 1..16 {
            code |= bits.take(1).ok_or(None)? as i32;
            let count = self.counts[length];
            if code - count < first {
                return Ok(self.symbols[(index + code - first) as usize]);
            }
            index += count;
            first = (first + count) << 1;
            code <<= 1;
        }
        Err(Some(SYMBOL))
    }
}

/// What igzip inflates into before it hands anything over: once it has more, a refusal further on is
/// never met.
const WINDOW: usize = 1 << 16;

/// How many bytes igzip makes of `deflated`, up to its end or the stream's, or its words for a refusal.
pub(crate) fn walk(deflated: &[u8]) -> Result<usize, &'static str> {
    let mut bits = Bits {
        bytes: deflated,
        at: 0,
    };
    let mut written = 0;
    loop {
        let last = bits.take(1);
        match block(&mut bits, &mut written) {
            Ok(()) if last == Some(0) && written <= WINDOW => {}
            Ok(()) | Err(None) => return Ok(written),
            Err(Some(words)) => return Err(words),
        }
    }
}

fn block(bits: &mut Bits<'_>, written: &mut usize) -> Step<()> {
    let (literals, distances) = match bits.take(2) {
        Some(0) => {
            bits.at = bits.at.div_ceil(8) * 8;
            let (length, check) = (bits.take(16).ok_or(None)?, bits.take(16).ok_or(None)?);
            if length != check ^ 0xffff {
                return Err(Some(BLOCK));
            }
            let left = bits.bytes.len().saturating_sub(bits.at / 8);
            bits.at += 8 * length;
            *written += length.min(left);
            return Ok(());
        }
        Some(1) => {
            let lengths = [(144, 8), (112, 9), (24, 7), (8, 8)];
            let lengths = lengths.map(|(count, length)| vec![length; count]);
            (Code::new(&lengths.concat()), Code::new(&[5; 30]))
        }
        Some(2) => dynamic(bits)?,
        Some(_) => return Err(Some(BLOCK)),
        None => return Err(None),
    };
    let (literals, distances) = (literals.ok_or(Some(BLOCK))?, distances.ok_or(Some(BLOCK))?);
    while *written <= WINDOW {
        let symbol = literals.next(bits)?;
        let length = match symbol {
            0..=255 => {
                *written += 1;
                continue;
            }
            256 => return Ok(()),
            285 => 258,
            257..=264 => symbol - 254,
            265..=284 => {
                let extra = (symbol - 261) / 4;
                let more = bits.take(extra as u32).ok_or(None)?;
                ((4 + (symbol - 261) % 4) << extra) + 3 + more
            }
            _ => return Err(Some(SYMBOL)),
        };
        let distance = match distances.next(bits)? {
            symbol @ 0..=3 => symbol + 1,
            symbol @ 4..=29 => {
                let extra = symbol / 2 - 1;
                let more = bits.take(extra as u32).ok_or(None)?;
                ((2 + symbol % 2) << extra) + 1 + more
            }
            _ => return Err(Some(SYMBOL)),
        };
        if distance > *written {
            return Err(Some(LOOKBACK));
        }
        *written += length;
    }
    Ok(())
}

/// The two codes a dynamic block starts with.
fn dynamic(bits: &mut Bits<'_>) -> Step<(Option<Code>, Option<Code>)> {
    const ORDER: [usize; 19] = [
        16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15,
    ];
    let mut take = |count| bits.take(count).ok_or(None);
    let (literals, distances, lengths) = (take(5)? + 257, take(5)? + 1, take(4)? + 4);
    if literals > 286 || distances > 30 {
        return Err(Some(BLOCK));
    }
    let mut own = [0; 19];
    for at in &ORDER[..lengths] {
        own[*at] = take(3)?;
    }
    let code = Code::new(&own).ok_or(Some(BLOCK))?;
    let mut all: Vec<usize> = Vec::new();
    while all.len() < literals + distances {
        let (length, times) = match code.next(bits).map_err(|words| words.map(|_| BLOCK))? {
            16 => (
                *all.last().ok_or(Some(BLOCK))?,
                3 + bits.take(2).ok_or(None)?,
            ),
            17 => (0, 3 + bits.take(3).ok_or(None)?),
            18 => (0, 11 + bits.take(7).ok_or(None)?),
            length => (length, 1),
        };
        all.extend(std::iter::repeat_n(length, times));
    }
    // Without a code for its end a block has none.
    if all.len() > literals + distances || all[256] == 0 {
        return Err(Some(BLOCK));
    }
    let (literals, distances) = all.split_at(literals);
    Ok((Code::new(literals), Code::new(distances)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_damage_has_its_words() {
        // The third type of block is none.
        assert_eq!(walk(&[0b111]), Err(BLOCK));
        // A stored block whose length does not match its check.
        assert_eq!(walk(&[1, 5, 0, 5, 0]), Err(BLOCK));
        // A stored block cut after two of its five bytes.
        assert_eq!(walk(&[1, 5, 0, 0xfa, 0xff, 1, 2]), Ok(2));
        // A stored block, then one of no type.
        assert_eq!(walk(&[0, 2, 0, 0xfd, 0xff, 1, 2, 7]), Err(BLOCK));
        // Fixed codes: 3 bases back before anything was written, then a length code of none.
        let bits = |text: &str| -> Vec<u8> {
            let bits: Vec<u8> = text
                .bytes()
                .filter(|b| *b != b' ')
                .map(|b| b - b'0')
                .collect();
            (bits.chunks(8))
                .map(|byte| byte.iter().rev().fold(0, |all, bit| all << 1 | bit))
                .collect()
        };
        assert_eq!(walk(&bits("1 10 0000001 00010")), Err(LOOKBACK));
        assert_eq!(walk(&bits("1 10 11000110")), Err(SYMBOL));
    }
}
