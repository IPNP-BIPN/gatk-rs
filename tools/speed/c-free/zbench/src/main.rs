//! Deflate codecs on whole BGZF blocks (and GenomicsDB tiles), single thread, best of 5 after a warm-up.
//!   zbench [--tiles DIR] BGZF_FILE...
//! Compress: the first 1,000 blocks' payloads at levels 1, 2, 5, 6; MB/s of input and bytes out.
//! Decompress: every block of the file as it was written; MB/s of output.
use std::mem::MaybeUninit;
use std::time::Instant;

macro_rules! zlib_api { ($m:ident, $def:ident, $inf:ident) => {
fn $def(data: &[u8], wb: i32, level: i32, out: &mut Vec<u8>) { use $m::*; unsafe {
    let mut s = MaybeUninit::<z_stream>::zeroed();
    assert_eq!(deflateInit2_(s.as_mut_ptr(), level, Z_DEFLATED, wb, 8, Z_DEFAULT_STRATEGY, zlibVersion(), std::mem::size_of::<z_stream>() as i32), Z_OK);
    let s = s.assume_init_mut(); let b = deflateBound(s, data.len() as _) as usize + 64; out.clear(); out.reserve(b);
    s.next_in = data.as_ptr() as *mut _; s.avail_in = data.len() as _; s.next_out = out.as_mut_ptr(); s.avail_out = b as _;
    assert_eq!(deflate(s, Z_FINISH), Z_STREAM_END); out.set_len(s.total_out as usize); deflateEnd(s); }}
fn $inf(data: &[u8], wb: i32, out: &mut Vec<u8>, cap: usize) { use $m::*; unsafe {
    let mut s = MaybeUninit::<z_stream>::zeroed();
    assert_eq!(inflateInit2_(s.as_mut_ptr(), wb, zlibVersion(), std::mem::size_of::<z_stream>() as i32), Z_OK);
    let s = s.assume_init_mut(); out.clear(); out.reserve(cap);
    s.next_in = data.as_ptr() as *mut _; s.avail_in = data.len() as _; s.next_out = out.as_mut_ptr(); s.avail_out = cap as _;
    assert_eq!(inflate(s, Z_FINISH), Z_STREAM_END); out.set_len(s.total_out as usize); inflateEnd(s); }}
}}
zlib_api!(libz_sys, c_def, c_inf);
zlib_api!(libz_rs_sys, r_def, r_inf);

fn best<F: FnMut()>(mut f: F) -> f64 {
    f();
    (0..5).map(|_| { let t = Instant::now(); f(); t.elapsed().as_secs_f64() }).fold(f64::MAX, f64::min)
}

/// One raw-deflate compressor at one level, writing into `out`. None: the codec has no such level.
fn compressor(name: &str, level: i32) -> Option<Box<dyn FnMut(&[u8], &mut Vec<u8>)>> {
    Some(match name {
        "C zlib" => Box::new(move |d, o| c_def(d, -15, level, o)),
        "zlib-rs" => Box::new(move |d, o| r_def(d, -15, level, o)),
        "miniz_oxide" => Box::new(move |d, o| *o = miniz_oxide::deflate::compress_to_vec(d, level as u8)),
        // One fast mode and no levels; zlib-wrapped, so the 2-byte header and adler32 are dropped.
        "fdeflate" if level == 1 => Box::new(|d, o| { let z = fdeflate::compress_to_vec(d); o.clear(); o.extend_from_slice(&z[2..z.len() - 4]); }),
        "fdeflate" => return None,
        "libdeflate (C)" => {
            let mut c = libdeflater::Compressor::new(libdeflater::CompressionLvl::new(level).unwrap());
            Box::new(move |d, o| { o.clear(); o.resize(c.deflate_compress_bound(d.len()), 0); let n = c.deflate_compress(d, o).unwrap(); o.truncate(n); })
        }
        "gkl-deflate zlib (Jdk)" => {
            let mut g = gkl_deflate::ReusableDeflater::new(level as usize, gkl_deflate::Flavour::Jdk);
            Box::new(move |d, o| g.deflate_into(d, o))
        }
        "gkl-deflate GATK (igzip 1-2)" => Box::new(move |d, o| *o = gkl_deflate::deflate_gkl(d, level as usize)),
        _ => unreachable!(),
    })
}
const COMPRESSORS: [&str; 7] = ["C zlib", "zlib-rs", "miniz_oxide", "fdeflate", "libdeflate (C)", "gkl-deflate zlib (Jdk)", "gkl-deflate GATK (igzip 1-2)"];

fn decompress(name: &str, d: &[u8], o: &mut Vec<u8>, n: usize, lib: &mut libdeflater::Decompressor) {
    match name {
        "C zlib" => c_inf(d, -15, o, n),
        "zlib-rs" => r_inf(d, -15, o, n),
        "miniz_oxide" => { o.clear(); o.resize(n, 0); let mut st = miniz_oxide::inflate::core::DecompressorOxide::new();
            let (_, _, w) = miniz_oxide::inflate::core::decompress(&mut st, d, o, 0, miniz_oxide::inflate::core::inflate_flags::TINFL_FLAG_USING_NON_WRAPPING_OUTPUT_BUF); assert_eq!(w, n); }
        "zune-inflate" => { *o = zune_inflate::DeflateDecoder::new_with_options(d, zune_inflate::DeflateOptions::default().set_size_hint(n)).decode_deflate().unwrap(); }
        "fdeflate" => { let mut z = Vec::with_capacity(d.len() + 6); z.extend_from_slice(&[0x78, 0x01]); z.extend_from_slice(d); z.extend_from_slice(&[0; 4]);
            o.clear(); o.resize(n, 0); let mut f = fdeflate::Decompressor::new(); f.ignore_adler32(); let (_, w) = f.read(&z, o, 0, true).unwrap(); assert_eq!(w, n); }
        "libdeflate (C)" => { o.clear(); o.resize(n, 0); assert_eq!(lib.deflate_decompress(d, o).unwrap(), n); }
        _ => unreachable!(),
    }
}
const DECOMPRESSORS: [&str; 6] = ["C zlib", "zlib-rs", "miniz_oxide", "zune-inflate", "fdeflate", "libdeflate (C)"];

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let tiles_dir = args.iter().position(|a| a == "--tiles").map(|i| { let d = args.remove(i + 1); args.remove(i); d });
    let mut out = Vec::new();
    let mut lib = libdeflater::Decompressor::new();
    for path in &args {
        let file = std::fs::read(path).unwrap();
        // BGZF blocks: BSIZE at bytes 16..18, deflate payload between the 18-byte header and the 8-byte footer.
        let mut blocks: Vec<(&[u8], usize)> = Vec::new();
        let mut at = 0;
        while at + 18 <= file.len() {
            let bsize = u16::from_le_bytes([file[at + 16], file[at + 17]]) as usize + 1;
            let isize = u32::from_le_bytes(file[at + bsize - 4..at + bsize].try_into().unwrap()) as usize;
            if isize > 0 { blocks.push((&file[at + 18..at + bsize - 8], isize)); }
            at += bsize;
        }
        let raw: usize = blocks.iter().map(|b| b.1).sum();
        println!("\n## {path}: {} blocks, {:.0} MB inflated", blocks.len(), raw as f64 / 1e6);
        println!("decompress, all blocks\tMB/s");
        for name in DECOMPRESSORS {
            let t = best(|| for (d, n) in &blocks { decompress(name, d, &mut out, *n, &mut lib); });
            println!("  {name}\t{:.0}", raw as f64 / 1e6 / t);
        }
        let payloads: Vec<Vec<u8>> = blocks.iter().take(1000).map(|(d, n)| { let mut o = Vec::new(); c_inf(d, -15, &mut o, *n); o }).collect();
        let input: usize = payloads.iter().map(Vec::len).sum();
        for level in [1, 2, 5, 6] {
            println!("compress L{level}, {:.0} MB in\tMB/s\tbytes out\tsize vs libdeflate", input as f64 / 1e6);
            let mut sizes = Vec::new();
            for name in COMPRESSORS {
                let Some(mut f) = compressor(name, level) else { continue };
                let mut size = 0;
                let t = best(|| { size = 0; for p in &payloads { f(p, &mut out); size += out.len(); } });
                // Each codec's output must inflate back to its input.
                for p in payloads.iter().take(50) { f(p, &mut out); let mut back = Vec::new(); c_inf(&out, -15, &mut back, p.len()); assert!(back == *p, "{name} L{level}"); }
                sizes.push((name, t, size));
            }
            let reference = sizes.iter().find(|s| s.0 == "libdeflate (C)").unwrap().2 as f64;
            for (name, t, size) in sizes { println!("  {name}\t{:.0}\t{size}\t{:.4}", input as f64 / 1e6 / t, size as f64 / reference); }
        }
    }
    if let Some(dir) = tiles_dir {
        let mut tiles = Vec::new();
        for e in std::fs::read_dir(dir).unwrap() {
            let p = e.unwrap().path();
            if p.extension().map_or(false, |x| x == "tile") {
                tiles.push((std::fs::read(&p).unwrap(), std::fs::read(p.with_extension("ref")).unwrap()));
            }
        }
        let reps = 200;
        let c = best(|| for _ in 0..reps { for (t, z) in &tiles { c_inf(z, 15, &mut out, t.len() + 64); } });
        let r = best(|| for _ in 0..reps { for (t, z) in &tiles { r_inf(z, 15, &mut out, t.len() + 64); } });
        println!("\n## GenomicsDB tiles ({} tiles x{reps})\ninflate  C {:.3}s  zlib-rs {:.3}s  time ratio {:.3}", tiles.len(), c, r, r / c);
        let c = best(|| for _ in 0..reps { for (t, _) in &tiles { c_def(t, 15, -1, &mut out); } });
        let r = best(|| for _ in 0..reps { for (t, _) in &tiles { r_def(t, 15, -1, &mut out); } });
        println!("deflate  C {:.3}s  zlib-rs {:.3}s  time ratio {:.3}", c, r, r / c);
    }
}
