//! deflaters FILE.bam MIB ROUNDS: what each library costs on one thread, on the same BGZF blocks.
//!
//! The file's first MIB of records go through every deflater in blocks of htsjdk's size, and the
//! file's own blocks through every inflater. The codecs take turns within a round, so a slow spell
//! of the machine falls on all of them. A first round, not timed, checks what each one writes.

use std::hash::Hasher;
use std::hint::black_box;
use std::io::Read;

use isal_sys::igzip_lib as isal;
use libz_rs_sys as z;

/// htsjdk's `DEFAULT_UNCOMPRESSED_BLOCK_SIZE`.
const BLOCK: usize = 65_498;

type Codec<'a> = (String, Box<dyn FnMut(&[u8], &mut Vec<u8>) + 'a>);

fn cpu_seconds() -> f64 {
    let mut time = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    // SAFETY: the call fills the timespec it is given.
    unsafe { libc::clock_gettime(libc::CLOCK_PROCESS_CPUTIME_ID, &mut time) };
    time.tv_sec as f64 + time.tv_nsec as f64 / 1e9
}

fn zlib_rs(level: i32) -> impl FnMut(&[u8], &mut Vec<u8>) {
    let mut stream = Box::new(std::mem::MaybeUninit::<z::z_stream>::zeroed());
    // SAFETY: a zeroed z_stream is what `deflateInit2_` documents as the start state; it is boxed,
    // so it never moves.
    let status = unsafe {
        z::deflateInit2_(
            stream.as_mut_ptr(),
            level,
            z::Z_DEFLATED,
            -15,
            8,
            z::Z_DEFAULT_STRATEGY,
            z::zlibVersion(),
            std::mem::size_of::<z::z_stream>() as i32,
        )
    };
    assert_eq!(status, z::Z_OK);
    move |block, out| {
        out.resize(2 * BLOCK, 0);
        // SAFETY: the stream was initialised above; both buffers outlive the call.
        unsafe {
            z::deflateReset(stream.as_mut_ptr());
            let stream = stream.assume_init_mut();
            stream.next_in = block.as_ptr().cast_mut();
            stream.avail_in = block.len() as u32;
            stream.next_out = out.as_mut_ptr();
            stream.avail_out = out.len() as u32;
            assert_eq!(z::deflate(stream, z::Z_FINISH), z::Z_STREAM_END);
            out.truncate(2 * BLOCK - stream.avail_out as usize);
        }
    }
}

fn libdeflate(level: i32) -> impl FnMut(&[u8], &mut Vec<u8>) {
    // SAFETY: a level from 0 to 12 is valid; the compressor lives as long as the program.
    let compressor = unsafe { libdeflate_sys::libdeflate_alloc_compressor(level) };
    assert!(!compressor.is_null());
    move |block, out| {
        out.resize(2 * BLOCK, 0);
        // SAFETY: both buffers outlive the call, with their own lengths.
        let written = unsafe {
            libdeflate_sys::libdeflate_deflate_compress(
                compressor,
                block.as_ptr().cast(),
                block.len(),
                out.as_mut_ptr().cast(),
                out.len(),
            )
        };
        assert_ne!(written, 0);
        out.truncate(written);
    }
}

/// ISA-L as GKL calls it: the Java level passed through, one stateless call a block.
fn isa_l(level: u32) -> impl FnMut(&[u8], &mut Vec<u8>) {
    // SAFETY: `isal_deflate_stateless_init` fills it before every use.
    let mut stream: Box<isal::isal_zstream> = Box::new(unsafe { std::mem::zeroed() });
    let size = if level == 2 {
        isal::ISAL_DEF_LVL2_DEFAULT
    } else {
        isal::ISAL_DEF_LVL1_DEFAULT
    };
    let mut tokens = vec![0u8; size as usize];
    move |block, out| {
        out.resize(2 * BLOCK, 0);
        // SAFETY: every buffer outlives the call, with its own length; ISA-L only reads `next_in`.
        unsafe {
            isal::isal_deflate_stateless_init(&mut *stream);
            stream.level = level;
            stream.level_buf = tokens.as_mut_ptr();
            stream.level_buf_size = tokens.len() as u32;
            stream.next_in = block.as_ptr().cast_mut();
            stream.avail_in = block.len() as u32;
            stream.next_out = out.as_mut_ptr();
            stream.avail_out = out.len() as u32;
            stream.end_of_stream = 1;
            stream.flush = isal::NO_FLUSH as u16;
            assert_eq!(
                isal::isal_deflate_stateless(&mut *stream),
                isal::COMP_OK as i32
            );
            out.truncate(2 * BLOCK - stream.avail_out as usize);
        }
    }
}

fn inflate_zlib_rs() -> impl FnMut(&[u8], &mut Vec<u8>) {
    let mut stream = Box::new(std::mem::MaybeUninit::<z::z_stream>::zeroed());
    // SAFETY: as for `deflateInit2_`.
    let status = unsafe {
        z::inflateInit2_(
            stream.as_mut_ptr(),
            -15,
            z::zlibVersion(),
            std::mem::size_of::<z::z_stream>() as i32,
        )
    };
    assert_eq!(status, z::Z_OK);
    move |block, out| {
        // SAFETY: as in `zlib_rs`; `out` has the block's inflated length.
        unsafe {
            z::inflateReset(stream.as_mut_ptr());
            let stream = stream.assume_init_mut();
            stream.next_in = block.as_ptr().cast_mut();
            stream.avail_in = block.len() as u32;
            stream.next_out = out.as_mut_ptr();
            stream.avail_out = out.len() as u32;
            assert_eq!(z::inflate(stream, z::Z_FINISH), z::Z_STREAM_END);
        }
    }
}

fn inflate_libdeflate() -> impl FnMut(&[u8], &mut Vec<u8>) {
    // SAFETY: the decompressor lives as long as the program.
    let decompressor = unsafe { libdeflate_sys::libdeflate_alloc_decompressor() };
    assert!(!decompressor.is_null());
    move |block, out| {
        // SAFETY: both buffers outlive the call, with their own lengths; a null size asks for
        // exactly `out.len()` bytes.
        let status = unsafe {
            libdeflate_sys::libdeflate_deflate_decompress(
                decompressor,
                block.as_ptr().cast(),
                block.len(),
                out.as_mut_ptr().cast(),
                out.len(),
                std::ptr::null_mut(),
            )
        };
        assert_eq!(status, 0);
    }
}

fn inflate_isa_l() -> impl FnMut(&[u8], &mut Vec<u8>) {
    // SAFETY: `isal_inflate_init` fills it before every use.
    let mut state: Box<isal::inflate_state> = Box::new(unsafe { std::mem::zeroed() });
    move |block, out| {
        // SAFETY: both buffers outlive the call, with their own lengths.
        unsafe {
            isal::isal_inflate_init(&mut *state);
            state.next_in = block.as_ptr().cast_mut();
            state.avail_in = block.len() as u32;
            state.next_out = out.as_mut_ptr();
            state.avail_out = out.len() as u32;
            assert_eq!(isal::isal_inflate_stateless(&mut *state), 0);
        }
    }
}

fn row(name: &str, mebibytes: f64, times: &mut [f64], ratio: Option<f64>) {
    times.sort_by(f64::total_cmp);
    let speed = |seconds: f64| mebibytes / seconds;
    println!(
        "| {name} | {:.0} | {:.0}–{:.0} | {} |",
        speed(times[times.len() / 2]),
        speed(times[times.len() - 1]),
        speed(times[0]),
        ratio.map_or("-".into(), |r| format!("{:.2} %", 100.0 * r)),
    );
}

fn main() {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    let limit = arguments[1].parse::<usize>().unwrap() << 20;
    let rounds: usize = arguments[2].parse().unwrap();

    let mut packed = Vec::new();
    std::fs::File::open(&arguments[0])
        .unwrap()
        .take(limit as u64)
        .read_to_end(&mut packed)
        .unwrap();
    let (mut at, mut raw, mut blocks) = (0, Vec::new(), Vec::new());
    let mut inflate = inflate_libdeflate();
    let mut out = Vec::new();
    while raw.len() < limit {
        assert_eq!(
            &packed[at + 12..at + 14],
            b"BC",
            "a block's only extra field"
        );
        let size = 1 + usize::from(u16::from_le_bytes([packed[at + 16], packed[at + 17]]));
        let body = at + 18..at + size - 8;
        let length = u32::from_le_bytes(packed[at + size - 4..at + size].try_into().unwrap());
        out.resize(length as usize, 0);
        inflate(&packed[body.clone()], &mut out);
        raw.extend_from_slice(&out);
        blocks.push((body, length as usize));
        at += size;
    }
    packed.truncate(at);
    let mebibytes = raw.len() as f64 / (1 << 20) as f64;

    let igzip = |level| {
        let mut state =
            igzip_pin::ReusableDeflater::new(level, igzip_pin::Flavour::Gkl { sse42: true });
        move |block: &[u8], out: &mut Vec<u8>| state.deflate_into(block, out)
    };
    let igzip_kernels = |level| {
        let mut state =
            igzip_x86::ReusableDeflater::new(level, igzip_x86::Flavour::Gkl { sse42: true });
        move |block: &[u8], out: &mut Vec<u8>| state.deflate_into(block, out)
    };
    let mut deflaters: Vec<Codec> = Vec::new();
    for level in [1, 2] {
        deflaters.push((
            format!("ISA-L {level} (what GATK runs at 2)"),
            Box::new(isa_l(level)),
        ));
        deflaters.push((
            format!("igzip port, pinned, {level}"),
            Box::new(igzip(level as usize)),
        ));
        deflaters.push((
            format!("igzip port, 1b1e83c, {level}"),
            Box::new(igzip_kernels(level as usize)),
        ));
        deflaters.push((
            format!("libdeflate {level}"),
            Box::new(libdeflate(level as i32)),
        ));
    }
    for level in [1, 2, 3] {
        deflaters.push((format!("zlib-rs {level}"), Box::new(zlib_rs(level))));
    }

    println!(
        "{mebibytes:.0} MiB of records, {} blocks read, {rounds} rounds, one thread\n",
        blocks.len()
    );
    println!("| deflate | MiB/s, median | range | size |\n|---|---|---|---|");
    let mut packed_sizes = Vec::new();
    for (name, codec) in &mut deflaters {
        let (mut size, mut hash) = (0, std::hash::DefaultHasher::new());
        for block in raw.chunks(BLOCK) {
            let mut packed = Vec::new();
            codec(block, &mut packed);
            size += packed.len();
            hash.write(&packed);
            let mut back = vec![0; block.len()];
            inflate(&packed, &mut back);
            assert!(back == block, "{name} writes what does not read back");
        }
        packed_sizes.push(size as f64 / raw.len() as f64);
        eprintln!("{name}: {size} bytes, {:016x}", hash.finish());
    }
    let mut times = vec![Vec::new(); deflaters.len()];
    for _ in 0..rounds {
        for ((_, codec), times) in deflaters.iter_mut().zip(&mut times) {
            let start = cpu_seconds();
            for block in raw.chunks(BLOCK) {
                codec(block, &mut out);
                black_box(&out);
            }
            times.push(cpu_seconds() - start);
        }
    }
    for (((name, _), times), ratio) in deflaters.iter().zip(&mut times).zip(&packed_sizes) {
        row(name, mebibytes, times, Some(*ratio));
    }

    println!("\n| inflate | MiB/s, median | range | |\n|---|---|---|---|");
    let mut inflaters: Vec<Codec> = vec![
        ("ISA-L (what GATK runs)".into(), Box::new(inflate_isa_l())),
        ("libdeflate".into(), Box::new(inflate_libdeflate())),
        ("zlib-rs".into(), Box::new(inflate_zlib_rs())),
    ];
    let mut times = vec![Vec::new(); inflaters.len() + 2];
    for _ in 0..rounds {
        for ((_, codec), times) in inflaters.iter_mut().zip(&mut times) {
            let start = cpu_seconds();
            for (body, length) in &blocks {
                out.resize(*length, 0);
                codec(&packed[body.clone()], &mut out);
                black_box(&out);
            }
            times.push(cpu_seconds() - start);
        }
        for (check, slot) in [(false, inflaters.len()), (true, inflaters.len() + 1)] {
            let start = cpu_seconds();
            let mut reader = htsjdk_bgzf::BgzfReader::new(&packed[..]);
            reader.set_check_crcs(check);
            while let Some(block) = reader.next_block().unwrap() {
                black_box(&block.data);
            }
            times[slot].push(cpu_seconds() - start);
        }
    }
    let names = inflaters.iter().map(|(name, _)| name.clone());
    let port = ["the port's reader", "the port's reader, CRC checked"].map(String::from);
    for (name, times) in names.chain(port).zip(&mut times) {
        row(&name, mebibytes, times, None);
    }
}
