//! glibc 2.35's `log10f` and `log10` on an x86-64 host with FMA, transcribed from the
//! disassembly of the broadinstitute/gatk:4.7.0.0 image's `libm.so.6` (Ubuntu GLIBC 2.35-0ubuntu3.8).
//!
//! Both are the fdlibm wrappers (`y*log10_2lo + ivln10*log(m)`, then `+ y*log10_2hi`) around
//! Szabolcs Nagy's `logf`/`log` (ARM optimized-routines, MIT OR Apache-2.0). The `log`/`logf` here
//! are the `-mfma` builds the ifunc picks on any host with FMA and AVX2, so every `mul_add` below
//! is a `vfmadd` in that build and every plain `*`/`+` is a separate rounding.
//! Only what GKL reaches is ported: positive inputs, normal for `log10f`; `log10` maps them onto
//! [0.5, 2), and takes zero and the subnormals the partially determined kernel can end on.

// glibc 2.35 __logf_data (FMA build reads tab, ln2, poly).
const LOGF_TAB: [(u64, u64); 16] = [
    (0x3ff661ec79f8f3be, 0xbfd57bf7808caade),
    (0x3ff571ed4aaf883d, 0xbfd2bef0a7c06ddb),
    (0x3ff49539f0f010b0, 0xbfd01eae7f513a67),
    (0x3ff3c995b0b80385, 0xbfcb31d8a68224e9),
    (0x3ff30d190c8864a5, 0xbfc6574f0ac07758),
    (0x3ff25e227b0b8ea0, 0xbfc1aa2bc79c8100),
    (0x3ff1bb4a4a1a343f, 0xbfba4e76ce8c0e5e),
    (0x3ff12358f08ae5ba, 0xbfb1973c5a611ccc),
    (0x3ff0953f419900a7, 0xbfa252f438e10c1e),
    (0x3ff0000000000000, 0x0000000000000000),
    (0x3fee608cfd9a47ac, 0x3faaa5aa5df25984),
    (0x3feca4b31f026aa0, 0x3fbc5e53aa362eb4),
    (0x3feb2036576afce6, 0x3fc526e57720db08),
    (0x3fe9c2d163a1aa2d, 0x3fcbc2860d224770),
    (0x3fe886e6037841ed, 0x3fd1058bc8a07ee1),
    (0x3fe767dcf5534862, 0x3fd4043057b6ee09),
];
const LOGF_LN2: u64 = 0x3fe62e42fefa39ef;
const LOGF_POLY: [u64; 3] = [0xbfd00ea348b88334, 0x3fd5575b0be00b6a, 0xbfdffffef20a4123];
// glibc 2.35 __log_data: ln2hi, ln2lo, poly[5], poly1[11], tab[128] {invc, logc}.
const LOG_LN2HI: u64 = 0x3fe62e42fefa3800;
const LOG_LN2LO: u64 = 0x3d2ef35793c76730;
const LOG_POLY: [u64; 5] = [
    0xbfe0000000000001,
    0x3fd555555551305b,
    0xbfcfffffffeb4590,
    0x3fc999b324f10111,
    0xbfc55575e506c89f,
];
const LOG_POLY1: [u64; 11] = [
    0xbfe0000000000000,
    0x3fd5555555555577,
    0xbfcffffffffffdcb,
    0x3fc999999995dd0c,
    0xbfc55555556745a7,
    0x3fc24924a344de30,
    0xbfbfffffa4423d65,
    0x3fbc7184282ad6ca,
    0xbfb999eb43b068ff,
    0x3fb78182f7afd085,
    0xbfb5521375d145cd,
];
const LOG_TAB: [(u64, u64); 128] = [
    (0x3ff734f0c3e0de9f, 0xbfd7cc7f79e69000),
    (0x3ff713786a2ce91f, 0xbfd76feec20d0000),
    (0x3ff6f26008fab5a0, 0xbfd713e31351e000),
    (0x3ff6d1a61f138c7d, 0xbfd6b85b38287800),
    (0x3ff6b1490bc5b4d1, 0xbfd65d5590807800),
    (0x3ff69147332f0cba, 0xbfd602d076180000),
    (0x3ff6719f18224223, 0xbfd5a8ca86909000),
    (0x3ff6524f99a51ed9, 0xbfd54f4356035000),
    (0x3ff63356aa8f24c4, 0xbfd4f637c36b4000),
    (0x3ff614b36b9ddc14, 0xbfd49da7fda85000),
    (0x3ff5f66452c65c4c, 0xbfd445923989a800),
    (0x3ff5d867b5912c4f, 0xbfd3edf439b0b800),
    (0x3ff5babccb5b90de, 0xbfd396ce448f7000),
    (0x3ff59d61f2d91a78, 0xbfd3401e17bda000),
    (0x3ff5805612465687, 0xbfd2e9e2ef468000),
    (0x3ff56397cee76bd3, 0xbfd2941b3830e000),
    (0x3ff54725e2a77f93, 0xbfd23ec58cda8800),
    (0x3ff52aff42064583, 0xbfd1e9e129279000),
    (0x3ff50f22dbb2bddf, 0xbfd1956d2b48f800),
    (0x3ff4f38f4734ded7, 0xbfd141679ab9f800),
    (0x3ff4d843cfde2840, 0xbfd0edd094ef9800),
    (0x3ff4bd3ec078a3c8, 0xbfd09aa518db1000),
    (0x3ff4a27fc3e0258a, 0xbfd047e65263b800),
    (0x3ff4880524d48434, 0xbfcfeb224586f000),
    (0x3ff46dce1b192d0b, 0xbfcf474a7517b000),
    (0x3ff453d9d3391854, 0xbfcea4443d103000),
    (0x3ff43a2744b4845a, 0xbfce020d44e9b000),
    (0x3ff420b54115f8fb, 0xbfcd60a22977f000),
    (0x3ff40782da3ef4b1, 0xbfccc00104959000),
    (0x3ff3ee8f5d57fe8f, 0xbfcc202956891000),
    (0x3ff3d5d9a00b4ce9, 0xbfcb81178d811000),
    (0x3ff3bd60c010c12b, 0xbfcae2c9ccd3d000),
    (0x3ff3a5242b75dab8, 0xbfca45402e129000),
    (0x3ff38d22cd9fd002, 0xbfc9a877681df000),
    (0x3ff3755bc5847a1c, 0xbfc90c6d69483000),
    (0x3ff35dce49ad36e2, 0xbfc87120a645c000),
    (0x3ff34679984dd440, 0xbfc7d68fb4143000),
    (0x3ff32f5cceffcb24, 0xbfc73cb83c627000),
    (0x3ff3187775a10d49, 0xbfc6a39a9b376000),
    (0x3ff301c8373e3990, 0xbfc60b3154b7a000),
    (0x3ff2eb4ebb95f841, 0xbfc5737d76243000),
    (0x3ff2d50a0219a9d1, 0xbfc4dc7b8fc23000),
    (0x3ff2bef9a8b7fd2a, 0xbfc4462c51d20000),
    (0x3ff2a91c7a0c1bab, 0xbfc3b08abc830000),
    (0x3ff293726014b530, 0xbfc31b996b490000),
    (0x3ff27dfa5757a1f5, 0xbfc2875490a44000),
    (0x3ff268b39b1d3bbf, 0xbfc1f3b9f879a000),
    (0x3ff2539d838ff5bd, 0xbfc160c8252ca000),
    (0x3ff23eb7aac9083b, 0xbfc0ce7f57f72000),
    (0x3ff22a012ba940b6, 0xbfc03cdc49fea000),
    (0x3ff2157996cc4132, 0xbfbf57bdbc4b8000),
    (0x3ff201201dd2fc9b, 0xbfbe370896404000),
    (0x3ff1ecf4494d480b, 0xbfbd17983ef94000),
    (0x3ff1d8f5528f6569, 0xbfbbf9674ed8a000),
    (0x3ff1c52311577e7c, 0xbfbadc79202f6000),
    (0x3ff1b17c74cb26e9, 0xbfb9c0c3e7288000),
    (0x3ff19e010c2c1ab6, 0xbfb8a646b372c000),
    (0x3ff18ab07bb670bd, 0xbfb78d01b3ac0000),
    (0x3ff1778a25efbcb6, 0xbfb674f145380000),
    (0x3ff1648d354c31da, 0xbfb55e0e6d878000),
    (0x3ff151b990275fdd, 0xbfb4485cdea1e000),
    (0x3ff13f0ea432d24c, 0xbfb333d94d6aa000),
    (0x3ff12c8b7210f9da, 0xbfb22079f8c56000),
    (0x3ff11a3028ecb531, 0xbfb10e4698622000),
    (0x3ff107fbda8434af, 0xbfaffa6c6ad20000),
    (0x3ff0f5ee0f4e6bb3, 0xbfadda8d4a774000),
    (0x3ff0e4065d2a9fce, 0xbfabbcece4850000),
    (0x3ff0d244632ca521, 0xbfa9a1894012c000),
    (0x3ff0c0a77ce2981a, 0xbfa788583302c000),
    (0x3ff0af2f83c636d1, 0xbfa5715e67d68000),
    (0x3ff09ddb98a01339, 0xbfa35c8a49658000),
    (0x3ff08cabaf52e7df, 0xbfa149e364154000),
    (0x3ff07b9f2f4e28fb, 0xbf9e72c082eb8000),
    (0x3ff06ab58c358f19, 0xbf9a55f152528000),
    (0x3ff059eea5ecf92c, 0xbf963d62cf818000),
    (0x3ff04949cdd12c90, 0xbf9228fb8caa0000),
    (0x3ff038c6c6f0ada9, 0xbf8c317b20f90000),
    (0x3ff02865137932a9, 0xbf8419355daa0000),
    (0x3ff0182427ea7348, 0xbf781203c2ec0000),
    (0x3ff008040614b195, 0xbf60040979240000),
    (0x3fefe01ff726fa1a, 0x3f6feff384900000),
    (0x3fefa11cc261ea74, 0x3f87dc41353d0000),
    (0x3fef6310b081992e, 0x3f93cea3c4c28000),
    (0x3fef25f63ceeadcd, 0x3f9b9fc114890000),
    (0x3feee9c8039113e7, 0x3fa1b0d8ce110000),
    (0x3feeae8078cbb1ab, 0x3fa58a5bd001c000),
    (0x3fee741aa29d0c9b, 0x3fa95c8340d88000),
    (0x3fee3a91830a99b5, 0x3fad276aef578000),
    (0x3fee01e009609a56, 0x3fb07598e598c000),
    (0x3fedca01e577bb98, 0x3fb253f5e30d2000),
    (0x3fed92f20b7c9103, 0x3fb42edd8b380000),
    (0x3fed5cac66fb5cce, 0x3fb606598757c000),
    (0x3fed272caa5ede9d, 0x3fb7da76356a0000),
    (0x3fecf26e3e6b2ccd, 0x3fb9ab434e1c6000),
    (0x3fecbe6da2a77902, 0x3fbb78c7bb0d6000),
    (0x3fec8b266d37086d, 0x3fbd431332e72000),
    (0x3fec5894bd5d5804, 0x3fbf0a3171de6000),
    (0x3fec26b533bb9f8c, 0x3fc067152b914000),
    (0x3febf583eeece73f, 0x3fc147858292b000),
    (0x3febc4fd75db96c1, 0x3fc2266ecdca3000),
    (0x3feb951e0c864a28, 0x3fc303d7a6c55000),
    (0x3feb65e2c5ef3e2c, 0x3fc3dfc33c331000),
    (0x3feb374867c9888b, 0x3fc4ba366b7a8000),
    (0x3feb094b211d304a, 0x3fc5933928d1f000),
    (0x3feadbe885f2ef7e, 0x3fc66acd2418f000),
    (0x3feaaf1d31603da2, 0x3fc740f8ec669000),
    (0x3fea82e63fd358a7, 0x3fc815c0f51af000),
    (0x3fea5740ef09738b, 0x3fc8e92954f68000),
    (0x3fea2c2a90ab4b27, 0x3fc9bb3602f84000),
    (0x3fea01a01393f2d1, 0x3fca8bed1c2c0000),
    (0x3fe9d79f24db3c1b, 0x3fcb5b515c01d000),
    (0x3fe9ae2505c7b190, 0x3fcc2967ccbcc000),
    (0x3fe9852ef297ce2f, 0x3fccf635d5486000),
    (0x3fe95cbaeea44b75, 0x3fcdc1bd3446c000),
    (0x3fe934c69de74838, 0x3fce8c01b8cfe000),
    (0x3fe90d4f2f6752e6, 0x3fcf5509c0179000),
    (0x3fe8e6528effd79d, 0x3fd00e6c121fb800),
    (0x3fe8bfce9fcc007c, 0x3fd071b80e93d000),
    (0x3fe899c0dabec30e, 0x3fd0d46b9e867000),
    (0x3fe87427aa2317fb, 0x3fd13687334bd000),
    (0x3fe84f00acb39a08, 0x3fd1980d67234800),
    (0x3fe82a49e8653e55, 0x3fd1f8ffe0cc8000),
    (0x3fe8060195f40260, 0x3fd2595fd7636800),
    (0x3fe7e22563e0a329, 0x3fd2b9300914a800),
    (0x3fe7beb377dcb5ad, 0x3fd3187210436000),
    (0x3fe79baa679725c2, 0x3fd377266dec1800),
    (0x3fe77907f2170657, 0x3fd3d54ffbaf3000),
    (0x3fe756cadbd6130c, 0x3fd432eee32fe000),
];

fn d(bits: u64) -> f64 {
    f64::from_bits(bits)
}

/// `logf` (`__logf_fma`) on [0.5, 2).
fn logf(x: f32) -> f32 {
    let ix = x.to_bits();
    if ix == 0x3f80_0000 {
        return 0.0;
    }
    let tmp = ix.wrapping_sub(0x3f33_0000);
    let i = ((tmp >> 19) & 15) as usize;
    let k = (tmp as i32) >> 23;
    let iz = ix.wrapping_sub(tmp & 0xff80_0000);
    let (invc, logc) = (d(LOGF_TAB[i].0), d(LOGF_TAB[i].1));
    let z = f32::from_bits(iz) as f64;
    let r = z.mul_add(invc, -1.0);
    let y0 = (k as f64).mul_add(d(LOGF_LN2), logc);
    let y = r.mul_add(d(LOGF_POLY[1]), d(LOGF_POLY[2]));
    let r2 = r * r;
    let t = r + y0;
    let y = r2.mul_add(d(LOGF_POLY[0]), y);
    r2.mul_add(y, t) as f32
}

/// `log10f` for a positive normal `x`.
pub fn log10f(x: f32) -> f32 {
    const LOG10_2LO: f32 = f32::from_bits(0x3554_27db);
    const IVLN10: f32 = f32::from_bits(0x3ede_5bd9);
    const LOG10_2HI: f32 = f32::from_bits(0x3e9a_2080);
    // `return x + x`: an overflowed or NaN result passes through.
    if !x.is_finite() {
        return x + x;
    }
    let hx = x.to_bits() as i32;
    debug_assert!(
        (0x0080_0000..0x7f80_0000).contains(&hx),
        "log10f({x}) is outside what GKL reaches"
    );
    let k = (hx >> 23) - 127;
    let i = ((k as u32) >> 31) as i32;
    let m = f32::from_bits(((hx & 0x007f_ffff) | ((0x7f - i) << 23)) as u32);
    let y = (k + i) as f32;
    let z = y * LOG10_2LO + IVLN10 * logf(m);
    z + y * LOG10_2HI
}

/// `log` (`__log_fma`) on [0.5, 2).
fn log(x: f64) -> f64 {
    let ix = x.to_bits();
    if ix.wrapping_sub(0x3fee_0000_0000_0000) <= 0x3_08ff_ffff_ffff {
        // Within 2^-4 of 1: the degree-11 polynomial and the hi/lo split of r^2/2.
        if ix == 0x3ff0_0000_0000_0000 {
            return 0.0;
        }
        let b = |n: usize| d(LOG_POLY1[n]);
        let r = x - 1.0;
        let p2 = r.mul_add(b(2), b(1));
        let p5 = r.mul_add(b(5), b(4));
        let r2 = r * r;
        let p8 = r.mul_add(b(8), b(7));
        let p2 = r2.mul_add(b(3), p2);
        let p5 = r2.mul_add(b(6), p5);
        let r3 = r * r2;
        let p8 = r2.mul_add(b(9), p8);
        let p8 = r3.mul_add(b(10), p8);
        let p = p8.mul_add(r3, p5);
        let p = p.mul_add(r3, p2);
        let w = r.mul_add(134_217_728.0, r);
        let rhi = (-134_217_728.0f64).mul_add(r, w);
        let rhi2 = rhi * rhi;
        let rlo = r - rhi;
        let hi = rhi2.mul_add(b(0), r);
        let lo = rhi2.mul_add(b(0), r - hi);
        let lo = (b(0) * rlo).mul_add(r + rhi, lo);
        return hi + p.mul_add(r3, lo);
    }
    let tmp = ix.wrapping_sub(0x3fe6_0000_0000_0000);
    let i = ((tmp >> 45) & 0x7f) as usize;
    let k = ((tmp as i64) >> 52) as i32;
    let iz = ix.wrapping_sub(tmp & 0xfff0_0000_0000_0000);
    let (invc, logc) = (d(LOG_TAB[i].0), d(LOG_TAB[i].1));
    let a = |n: usize| d(LOG_POLY[n]);
    let kd = k as f64;
    let r = f64::from_bits(iz).mul_add(invc, -1.0);
    let w = kd.mul_add(d(LOG_LN2HI), logc);
    let q = r.mul_add(a(2), a(1));
    let hi = r + w;
    let r2 = r * r;
    let lo = kd.mul_add(d(LOG_LN2LO), (w - hi) + r);
    let r3 = r * r2;
    let s = r.mul_add(a(4), a(3));
    let lo = r2.mul_add(a(0), lo);
    let s = s.mul_add(r2, q);
    r3.mul_add(s, lo) + hi
}

/// `log10` for a positive normal `x`.
pub fn log10(x: f64) -> f64 {
    const LOG10_2LO: f64 = f64::from_bits(0x3d59_fef3_11f1_2b36);
    const IVLN10: f64 = f64::from_bits(0x3fdb_cb7b_1526_e50e);
    const LOG10_2HI: f64 = f64::from_bits(0x3fd3_4413_509f_6000);
    // `return x + x`: an overflowed or NaN result passes through.
    if !x.is_finite() {
        return x + x;
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    // A subnormal is scaled by 2^54 first.
    let (scaled, below) = if x < f64::MIN_POSITIVE {
        (x * f64::from_bits(0x4350_0000_0000_0000), 54)
    } else {
        (x, 0)
    };
    let hx = scaled.to_bits() as i64;
    debug_assert!(hx > 0, "log10({x}) is outside what GKL reaches");
    let k = (hx >> 52) - 1023 - below;
    let i = ((k as u64) >> 63) as i64;
    let m = f64::from_bits(((hx & 0x000f_ffff_ffff_ffff) | ((0x3ff - i) << 52)) as u64);
    let y = (k + i) as f64;
    let z = y * LOG10_2LO + IVLN10 * log(m);
    z + y * LOG10_2HI
}

#[cfg(test)]
mod tests {
    use super::log10;

    /// A subnormal is scaled before its exponent is read. The bits are `x86-validation.yml`'s to
    /// check; here, that the scaling is undone.
    #[test]
    fn a_subnormal_has_its_own_logarithm() {
        for x in [
            5e-324,
            1e-320,
            2.2e-308,
            f64::MIN_POSITIVE,
            3e-308,
            0.5,
            7e300,
        ] {
            let (ours, theirs) = (log10(x), x.log10());
            assert!(
                (ours - theirs).abs() < 1e-12,
                "log10({x}): {ours}, {theirs}"
            );
        }
    }
}
