//! The rows of an SQLite table that hold a text in one column, as `SELECT * FROM table WHERE "column"
//! == "text"` gives them: all that Funcotator asks of its COSMIC database.
//!
//! The file is as <https://www.sqlite.org/fileformat2.html> has it.
// shortcut: a UTF-8 database, a table with row ids, and no journal to play back; take an SQLite crate
// when another query is needed and the shipped binary may need a C compiler.

use std::cmp::Ordering;
use std::fs::File;
use std::io::{Error, ErrorKind, Read, Result, Seek, SeekFrom};
use std::path::Path;

/// `BTCURSOR_MAX_DEPTH`: no b-tree of a sound database is deeper.
const DEEPEST: usize = 20;

fn malformed() -> Error {
    Error::new(ErrorKind::InvalidData, "database disk image is malformed")
}

/// The big-endian number in `bytes`' first `width`.
fn number(bytes: &[u8], width: usize) -> Result<usize> {
    let bytes = bytes.get(..width).ok_or_else(malformed)?;
    Ok(bytes.iter().fold(0, |n, byte| n << 8 | usize::from(*byte)))
}

/// A varint, and what follows it.
fn varint(bytes: &[u8]) -> Result<(i64, &[u8])> {
    let mut value = 0;
    for (at, byte) in bytes.iter().enumerate().take(9) {
        if at == 8 {
            return Ok((value << 8 | i64::from(*byte), &bytes[9..]));
        }
        value = value << 7 | i64::from(byte & 0x7f);
        if byte & 0x80 == 0 {
            return Ok((value, &bytes[at + 1..]));
        }
    }
    Err(malformed())
}

#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Text(String),
    Integer(i64),
    /// NULL, and a real or a blob, which no text column holds.
    Null,
}

/// What a record holds in a column: the types its header lists tell how long each value is.
pub fn value(record: &[u8], column: usize) -> Result<Value> {
    let (size, rest) = varint(record)?;
    let (from, size) = (record.len() - rest.len(), size as usize);
    let mut types = record.get(from..size).ok_or_else(malformed)?;
    let mut body = &record[size..];
    for at in 0.. {
        // A row written before the column was added.
        if types.is_empty() {
            break;
        }
        let kind;
        (kind, types) = varint(types)?;
        let length = match kind {
            0 | 8 | 9 => 0,
            1..=4 => kind,
            5 => 6,
            6 | 7 => 8,
            12.. => (kind - 12) / 2,
            _ => return Err(malformed()),
        };
        let (bytes, rest) = (body.split_at_checked(length as usize)).ok_or_else(malformed)?;
        if at == column {
            return Ok(match kind {
                1..=6 => {
                    let sign = if bytes[0] & 0x80 == 0 { 0 } else { -1 };
                    let extend = |n: i64, byte: &u8| n << 8 | i64::from(*byte);
                    Value::Integer(bytes.iter().fold(sign, extend))
                }
                8 | 9 => Value::Integer(kind - 8),
                13.. if kind % 2 == 1 => Value::Text(String::from_utf8_lossy(bytes).into_owned()),
                _ => Value::Null,
            });
        }
        body = rest;
    }
    Ok(Value::Null)
}

/// What a `CREATE` lists in its first parentheses, each item as its name and what follows that, and
/// what follows them.
fn listed(sql: &str) -> (Vec<(String, String)>, &str) {
    const QUOTES: [(char, char); 4] = [('"', '"'), ('\'', '\''), ('`', '`'), ('[', ']')];
    let closing = |c: char| {
        QUOTES
            .iter()
            .find(|(open, _)| *open == c)
            .map(|(_, end)| *end)
    };
    let (mut depth, mut quote, mut from) = (0, None, 0);
    let mut items = Vec::new();
    let mut end = sql.len();
    for (at, c) in sql.char_indices() {
        match c {
            _ if quote.is_some() => {
                if quote == Some(c) {
                    quote = None;
                }
            }
            '(' => {
                depth += 1;
                if depth == 1 {
                    from = at + 1;
                }
            }
            ',' if depth == 1 => {
                items.push(sql[from..at].trim());
                from = at + 1;
            }
            ')' => {
                depth -= 1;
                if depth == 0 {
                    items.push(sql[from..at].trim());
                    end = at + 1;
                    break;
                }
            }
            _ => quote = closing(c),
        }
    }
    let named = items.iter().map(|item| {
        let quote = item.chars().next().and_then(closing);
        let (name, rest) = match quote {
            Some(end) => item[1..].split_once(end),
            None => item.split_once(char::is_whitespace),
        }
        .unwrap_or((item, ""));
        (name.to_string(), rest.trim().to_string())
    });
    (named.collect(), sql[end..].trim())
}

/// A b-tree's page, taken apart.
struct Node {
    leaf: bool,
    of_index: bool,
    cells: Vec<Cell>,
    /// The child after the last cell's.
    last: u32,
}

struct Cell {
    /// The child whose keys come before this one's.
    child: u32,
    rowid: i64,
    length: usize,
    /// The page from the payload on.
    bytes: Vec<u8>,
}

struct Pages {
    file: File,
    size: usize,
    /// The bytes of a page that its b-tree may use.
    usable: usize,
}

impl Pages {
    fn page(&mut self, number: u32) -> Result<Vec<u8>> {
        let before = number.checked_sub(1).ok_or_else(malformed)?;
        let mut page = vec![0; self.size];
        let start = u64::from(before) * self.size as u64;
        self.file.seek(SeekFrom::Start(start))?;
        self.file.read_exact(&mut page)?;
        Ok(page)
    }

    fn node(&mut self, page: u32) -> Result<Node> {
        let bytes = self.page(page)?;
        // The first page begins with the file's header.
        let header = &bytes[if page == 1 { 100 } else { 0 }..];
        let (leaf, of_index) = match header[0] {
            2 => (false, true),
            5 => (false, false),
            10 => (true, true),
            13 => (true, false),
            _ => return Err(malformed()),
        };
        let pointers = &header[if leaf { 8 } else { 12 }..];
        let cell = |at: usize| {
            let start = number(pointers.get(2 * at..).ok_or_else(malformed)?, 2)?;
            let mut rest = bytes.get(start..self.usable).ok_or_else(malformed)?;
            let mut child = 0;
            if !leaf {
                child = number(rest, 4)? as u32;
                rest = &rest[4..];
            }
            let (mut length, mut rowid) = (0, 0);
            if leaf || of_index {
                (length, rest) = varint(rest)?;
            }
            if !of_index {
                (rowid, rest) = varint(rest)?;
            }
            Ok(Cell {
                child,
                rowid,
                length: length as usize,
                bytes: rest.to_vec(),
            })
        };
        Ok(Node {
            leaf,
            of_index,
            cells: (0..number(&header[3..], 2)?)
                .map(cell)
                .collect::<Result<_>>()?,
            last: if leaf {
                0
            } else {
                number(&header[8..], 4)? as u32
            },
        })
    }

    /// A cell's record: what its page holds of it, then what its overflow pages do.
    fn record(&mut self, cell: &Cell, of_index: bool) -> Result<Vec<u8>> {
        let (usable, length) = (self.usable, cell.length);
        let most = match of_index {
            true => (usable - 12) * 64 / 255 - 23,
            false => usable - 35,
        };
        let mut held = length;
        if length > most {
            let least = (usable - 12) * 32 / 255 - 23;
            held = least + (length - least) % (usable - 4);
            if held > most {
                held = least;
            }
        }
        let (start, rest) = (cell.bytes.split_at_checked(held)).ok_or_else(malformed)?;
        let mut record = start.to_vec();
        let mut next = if held < length { number(rest, 4)? } else { 0 };
        while record.len() < length {
            let page = self.page(next as u32)?;
            let left = (length - record.len()).min(usable - 4);
            record.extend_from_slice(&page[4..4 + left]);
            next = number(&page, 4)?;
        }
        Ok(record)
    }

    /// Every record of the table under `page`, in the order of their row ids.
    fn scan(
        &mut self,
        page: u32,
        depth: usize,
        take: &mut dyn FnMut(Vec<u8>) -> Result<()>,
    ) -> Result<()> {
        let node = self.node(page)?;
        if depth == DEEPEST || node.of_index {
            return Err(malformed());
        }
        for cell in &node.cells {
            if node.leaf {
                take(self.record(cell, false)?)?;
            } else {
                self.scan(cell.child, depth + 1, take)?;
            }
        }
        if !node.leaf {
            self.scan(node.last, depth + 1, take)?;
        }
        Ok(())
    }

    /// The record of a row of the table at `root`.
    fn row(&mut self, root: u32, rowid: i64) -> Result<Vec<u8>> {
        let mut page = root;
        for _ in 0..DEEPEST {
            let node = self.node(page)?;
            let at = node.cells.partition_point(|cell| cell.rowid < rowid);
            page = match node.cells.get(at) {
                Some(cell) if node.leaf && cell.rowid == rowid => return self.record(cell, false),
                _ if node.leaf || node.of_index => break,
                Some(cell) => cell.child,
                None => node.last,
            };
        }
        Err(malformed())
    }

    /// The row ids of the entries for `text` in the index under `page`, in order.
    fn find(&mut self, page: u32, depth: usize, text: &str, found: &mut Vec<i64>) -> Result<()> {
        let node = self.node(page)?;
        if depth == DEEPEST || !node.of_index {
            return Err(malformed());
        }
        for cell in &node.cells {
            let entry = self.record(cell, true)?;
            // Everything else comes before text.
            let order = match value(&entry, 0)? {
                Value::Text(key) => (*key).cmp(text),
                _ => Ordering::Less,
            };
            if !node.leaf && order != Ordering::Less {
                self.find(cell.child, depth + 1, text, found)?;
            }
            match (order, value(&entry, 1)?) {
                (Ordering::Less, _) => {}
                (Ordering::Equal, Value::Integer(rowid)) => found.push(rowid),
                (Ordering::Equal, _) => return Err(malformed()),
                (Ordering::Greater, _) => return Ok(()),
            }
        }
        if !node.leaf {
            self.find(node.last, depth + 1, text, found)?;
        }
        Ok(())
    }
}

/// A table, to be asked for the rows that hold a text in its column `key`.
pub struct Table {
    pages: Pages,
    root: u32,
    columns: Vec<String>,
    /// `None` for a table without that column, whose quoted name is then a text itself.
    key: Option<usize>,
    /// An index of that column.
    index: Option<u32>,
}

impl Table {
    pub fn open(path: &Path, table: &str, key: &str) -> Result<Table> {
        let mut file = File::open(path)?;
        let mut header = [0; 100];
        file.read_exact(&mut header)?;
        let size = match number(&header[16..], 2)? {
            1 => 1 << 16,
            size => size,
        };
        let usable = size - usize::from(header[20]).min(size);
        // UTF-8 is encoding 1.
        let sound = header.starts_with(b"SQLite format 3\0") && header[56..60] == [0, 0, 0, 1];
        if !sound || usable < 480 {
            return Err(malformed());
        }
        let mut pages = Pages { file, size, usable };

        // `sqlite_schema`: type, name, tbl_name, rootpage, sql.
        let mut schema = Vec::new();
        pages.scan(1, 0, &mut |record| {
            let text = |column| {
                Ok::<_, Error>(match value(&record, column)? {
                    Value::Text(text) => text,
                    _ => String::new(),
                })
            };
            let root = match value(&record, 3)? {
                Value::Integer(root) => root as u32,
                _ => 0,
            };
            let on_it = text(2)?.eq_ignore_ascii_case(table);
            if on_it {
                schema.push((text(0)?, root, text(4)?));
            }
            Ok(())
        })?;
        let of = |kind: &'static str| schema.iter().filter(move |(of, ..)| of == kind);
        let (_, root, sql) = of("table").next().ok_or_else(malformed)?;
        let (columns, options) = listed(sql);
        if options.to_uppercase().contains("WITHOUT") {
            return Err(malformed());
        }
        // One of the column alone, in its own order and over every row.
        let index = of("index").find(|(_, _, sql)| {
            let (items, condition) = listed(sql);
            matches!(&items[..], [(name, order)]
                if name.eq_ignore_ascii_case(key) && order.is_empty() && condition.is_empty())
        });
        let columns = columns.into_iter().map(|(name, _)| name).collect();
        let mut table = Table {
            pages,
            root: *root,
            columns,
            key: None,
            index: index.map(|(_, root, _)| *root),
        };
        table.key = table.column(key);
        Ok(table)
    }

    pub fn column(&self, name: &str) -> Option<usize> {
        let mut columns = self.columns.iter();
        columns.position(|column| column.eq_ignore_ascii_case(name))
    }

    /// The records of the rows whose key is `text`, to be read with [`value`].
    pub fn records(&mut self, text: &str) -> Result<Vec<Vec<u8>>> {
        let Some(key) = self.key else {
            return Ok(Vec::new());
        };
        let mut records = Vec::new();
        let Some(index) = self.index else {
            self.pages.scan(self.root, 0, &mut |record| {
                if matches!(value(&record, key)?, Value::Text(found) if found == text) {
                    records.push(record);
                }
                Ok(())
            })?;
            return Ok(records);
        };
        let mut rowids = Vec::new();
        self.pages.find(index, 0, text, &mut rowids)?;
        for rowid in rowids {
            records.push(self.pages.row(self.root, rowid)?);
        }
        Ok(records)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A gzipped database that SQLite 3.55 made in pages of 512 bytes, which gives its table and its
    /// index two levels and one row overflow pages.
    const COSMIC: &str = "\
        H4sIAAAAAAAC/+2XPWxbVRTHz9/Os520TtM4r66bNnl1PxLnw/XzZ+OkqZ3UtFXdUFIn6kRlwKRuazskjtQyoBaEGMrA\
        QCUQKgMDSGVoBwYYkEoHBhgYoBIDCwNLB6QqCAYYuNfuyQccCSSERGnO8PS71/fc/z33f997fqefypfrJev52kKlWLdi\
        5CCAMpZFpJCojVZDt1vWtEF/HQ4K33jLqwGDhCV1eXTjmMPl7w1grlx9rnTpaKlaOq5hsrZYKT/rmZzOZQs56/jUkdwZ\
        a+VH68kpqzmgP6g7rWqxUgqGrnrg9gcCuHqhXnzmYqk5onl1PJyokJ3I54Rcq5A7UxiygieX6sV6uVa1stk/982VqrVK\
        yZqvLZZ1e2XAqYVypbhw2VLdD2cKGaowJx7o+tz4FT/jAa7gPGaQwQBMZfF9ukd36CZdpyt0nmYos35TfKZhBrzmiens\
        6fnwUTs6u3ihXPV1NToLpxKx1c4un2F288hpOxU91hjaKQz1bRUm7epo5DdHqvxYM3+LpN8u6XvX60ea+Zsl/U2Sftt6\
        fbuZ3yrpeyR9t1i/S9I3JP0WsX6npO+Q9NHIV54ZY/pOHtDOm/reNJWpuI97uIObuL7h///a/z/U/4/9H5DWH5LW3y+u\
        v09a/35p/ftE//ZK+nsk/aDo325J35L0e0X/eiT9XZL+TrH+bkl/h6QfEOvfLun7Jf1tUv3a/05l7d/y/18I35i0/lFp\
        /WnRvxFp/w5K+5cS/UtK+glJPy76F5P0o5K+LfoXkfQPSPphsf5hSX9I0h+U6tceXNqIxzb0/e+idwhe+om+obv0oWr8\
        N6J9wjD9RFMz+fx8eNbOmVl1gP00MZ19QrWTkUgulU4MJzsy+lyv7e45bJiUavSk0nY8Ek/E7FhyeIX844bZyxP1N1JC\
        qfTIsP3quUMusy91zVid7OyJZMQezwnzxCOPuvfaev1RByzr/W7DMr7D1/gSd/EJbuMDvKveBq/jFbyIF3AOZzGLkziC\
        UUQRggU/2mHQb7Ss3hHf07f0FX1On9JH6gS9R2/TG/QavURLdHHVUI/ThH4mdTJ0MLQzbGZoY/AwuBhaGBwa9PGY0KAf\
        bKMMIwwphgRDjMFmOMAwzDDIEGLoY9jHsIdhN0Mvwy6GboYAg5/BZPAxbGXYwuBl2MTQyuBmMBicbqfZqkF36AOcZcgw\
        HG6AcqJ1xQr9gT+kbMIv+BE/bPj/GPivYJzhkPbfxORa/7/AZ/gYt/A+buBNXMPLuIx5zOFp9a8wr4ZuxPrg4zjGkGY4\
        yJBkiDNEGSIMYYYhhgGGfob9DHsZggwWQw/DToYdDNsZtjF0/Q5rWEEqABQAAA==";

    /// That database in a file of its own, which `name` tells from another test's.
    pub(crate) fn cosmic(name: &str) -> std::path::PathBuf {
        let bytes = gatk_corpus::decode_base64(COSMIC);
        let mut database = Vec::new();
        let mut gzip = flate2::read::GzDecoder::new(&bytes[..]);
        gzip.read_to_end(&mut database).unwrap();
        let file = format!("sqlite_rows_{name}_{}.db", std::process::id());
        let path = std::env::temp_dir().join(file);
        std::fs::write(&path, database).unwrap();
        path
    }

    #[test]
    fn the_rows_of_a_text_come_with_an_index_or_without() {
        let path = cosmic("rows");
        let mut table = Table::open(&path, "cosmic", "Gene name").unwrap();
        assert!(table.index.is_some());
        let change = table.column("Mutation AA").unwrap();
        let site = table.column("primary site").unwrap();
        for _ in 0..2 {
            let mut texts = |gene: &str, column: usize| -> Vec<Value> {
                let records = table.records(gene).unwrap();
                (records.iter())
                    .map(|record| value(record, column).unwrap())
                    .collect()
            };
            let text = |text: &str| Value::Text(text.to_string());
            assert_eq!(texts("TP53", change).len(), 30);
            assert_eq!(
                texts("BRAF", change)[..3],
                [text("p.V600_K601>E"), text("p.(V600E)"), Value::Null]
            );
            assert_eq!(texts("BRAF", site)[0], text(&"x".repeat(700)));
            assert_eq!(texts("NOPE", site), []);
            table.index = None;
        }
        let other = Table::open(&path, "Other", "Gene name");
        std::fs::remove_file(&path).unwrap();
        assert!(other.is_err());
    }

    #[test]
    fn a_create_lists_its_columns() {
        let sql =
            "CREATE TABLE t(\"a, (b\" TEXT, [c d], e INT CHECK (e IN (1, 2)), `f`) WITHOUT ROWID";
        let (items, options) = listed(sql);
        let names: Vec<&str> = items.iter().map(|(name, _)| &**name).collect();
        assert_eq!(names, ["a, (b", "c d", "e", "f"]);
        assert_eq!(items[2].1, "INT CHECK (e IN (1, 2))");
        assert_eq!(options, "WITHOUT ROWID");
    }
}
