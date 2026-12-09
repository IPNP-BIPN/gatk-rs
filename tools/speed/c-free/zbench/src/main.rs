//! C zlib (libz-sys) against zlib-rs (libz-rs-sys), single thread, best of 5 after one warm-up.
//!   zbench [--tiles DIR] BGZF_FILE...   (BAM, VCF.gz: any BGZF file)
use std::mem::MaybeUninit;
use std::time::Instant;

macro_rules! backend { ($m:ident, $def:ident, $inf:ident) => {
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
backend!(libz_sys, c_def, c_inf);
backend!(libz_rs_sys, r_def, r_inf);

fn best<F: FnMut()>(mut f: F) -> f64 {
    f();
    (0..5).map(|_| { let t = Instant::now(); f(); t.elapsed().as_secs_f64() }).fold(f64::MAX, f64::min)
}

fn main() {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let tiles_dir = args.iter().position(|a| a == "--tiles").map(|i| { let d = args.remove(i + 1); args.remove(i); d });
    let mut out = Vec::new();
    for path in &args {
    let bam = std::fs::read(path).unwrap();
    // BGZF blocks: BSIZE at bytes 16..18, deflate payload between the 18-byte header and the 8-byte footer.
    let mut blocks: Vec<(&[u8], usize)> = Vec::new();
    let mut at = 0;
    while at + 18 <= bam.len() {
        let bsize = u16::from_le_bytes([bam[at + 16], bam[at + 17]]) as usize + 1;
        let isize = u32::from_le_bytes(bam[at + bsize - 4..at + bsize].try_into().unwrap()) as usize;
        if isize > 0 { blocks.push((&bam[at + 18..at + bsize - 8], isize)); }
        at += bsize;
    }
    let raw: u64 = blocks.iter().map(|b| b.1 as u64).sum();
    println!("{path}: {} blocks, {:.0} MB inflated", blocks.len(), raw as f64 / 1e6);
    let c = best(|| for (d, n) in &blocks { c_inf(d, -15, &mut out, *n); });
    let r = best(|| for (d, n) in &blocks { r_inf(d, -15, &mut out, *n); });
    println!("inflate  C {:.3}s  zlib-rs {:.3}s  time ratio {:.3}", c, r, r / c);
    // Deflate: the payloads of the first 2,000 blocks (~130 MB of BAM), at the levels the tools use.
    let payloads: Vec<Vec<u8>> = blocks.iter().take(2000).map(|(d, n)| { let mut o = Vec::new(); c_inf(d, -15, &mut o, *n); o }).collect();
    for level in [1, 2, 5, 6] {
        let (mut cs, mut rs) = (0usize, 0usize);
        let c = best(|| { cs = 0; for p in &payloads { c_def(p, -15, level, &mut out); cs += out.len(); } });
        let r = best(|| { rs = 0; for p in &payloads { r_def(p, -15, level, &mut out); rs += out.len(); } });
        println!("deflate  L{level} C {:.3}s {} B  zlib-rs {:.3}s {} B  time ratio {:.3}  size ratio {:.4}", c, cs, r, rs, r / c, rs as f64 / cs as f64);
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
        // The golden's tiles are small; repeat them so one pass is long enough to time.
        let reps = 200;
        let c = best(|| for _ in 0..reps { for (t, z) in &tiles { c_inf(z, 15, &mut out, t.len() + 64); } });
        let r = best(|| for _ in 0..reps { for (t, z) in &tiles { r_inf(z, 15, &mut out, t.len() + 64); } });
        println!("inflate  GenomicsDB tiles x{reps}  C {:.3}s  zlib-rs {:.3}s  ratio {:.3}", c, r, r / c);
        let c = best(|| for _ in 0..reps { for (t, _) in &tiles { c_def(t, 15, -1, &mut out); } });
        let r = best(|| for _ in 0..reps { for (t, _) in &tiles { r_def(t, 15, -1, &mut out); } });
        println!("deflate  GenomicsDB tiles x{reps}  C {:.3}s  zlib-rs {:.3}s  ratio {:.3}", c, r, r / c);
    }
}
