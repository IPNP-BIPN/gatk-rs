//! glibc 2.35's `exp`, `log`, `log1p`, `expm1`, `erfc` and `pow` as an x86-64 without FMA or AVX2
//! runs them: the SSE2 builds that `GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2,-FMA,...` leaves the
//! ifunc to pick, which is what the frozen gCNV reference runs
//! (`docs/gcnv-reproducible-oracle.md`). numpy's float64 `exp`, `log`, `log1p`, `expm1`, its scalar
//! `**` and pytensor's generated C call these.
//!
//! `exp`, `log` and `pow` are ARM's optimized-routines (MIT) as glibc compiles them without
//! `__FP_FAST_FMA`; `log1p`, `expm1` and `erfc` are fdlibm's, which have no ifunc variant. None is
//! correctly rounded, so each is the algorithm, operation for operation, with the tables glibc
//! carries. Checked against numpy in the image on 1.2 million points each for the first four
//! (`tools/python-tools/probe_gcnv_libm.py`), `pow` on 309,669 cases and `erfc` (a transcription
//! of this code) on 600,000; the tests keep vectors of the last two.

// fdlibm's constants as glibc's source spells them.
#![allow(clippy::excessive_precision)]

use crate::libm_pow_two::EXP_TABLE;

fn top12(x: f64) -> u32 {
    (x.to_bits() >> 52) as u32
}

/// `__exp`, `e_exp.c` with `TOINT_INTRINSICS` and `EXP_USE_TOINT_NARROW` off.
pub fn exp(x: f64) -> f64 {
    const INV_LN2_N: f64 = f64::from_bits(0x40671547652b82fe);
    const NEG_LN2_HI_N: f64 = f64::from_bits(0xbf762e42fefa0000);
    const NEG_LN2_LO_N: f64 = f64::from_bits(0xbd0cf79abc9e3b3a);
    const SHIFT: f64 = f64::from_bits(0x4338000000000000);
    const C2: f64 = f64::from_bits(0x3fdffffffffffdbd);
    const C3: f64 = f64::from_bits(0x3fc555555555543c);
    const C4: f64 = f64::from_bits(0x3fa55555cf172b91);
    const C5: f64 = f64::from_bits(0x3f81111167a4d017);

    let mut abstop = top12(x) & 0x7ff;
    if abstop.wrapping_sub(top12(f64::from_bits(0x3c90000000000000)))
        >= top12(512.0) - top12(f64::from_bits(0x3c90000000000000))
    {
        if abstop.wrapping_sub(top12(f64::from_bits(0x3c90000000000000))) >= 0x8000_0000 {
            return 1.0 + x;
        }
        if abstop >= top12(1024.0) {
            if x.to_bits() == f64::NEG_INFINITY.to_bits() {
                return 0.0;
            }
            if abstop >= top12(f64::INFINITY) {
                return 1.0 + x;
            }
            return if x.to_bits() >> 63 != 0 {
                0.0
            } else {
                f64::INFINITY
            };
        }
        abstop = 0;
    }
    let z = INV_LN2_N * x;
    let kd = z + SHIFT;
    let ki = kd.to_bits();
    let kd = kd - SHIFT;
    let r = x + kd * NEG_LN2_HI_N + kd * NEG_LN2_LO_N;
    let idx = 2 * (ki % 128) as usize;
    let top = ki << 45;
    let tail = f64::from_bits(EXP_TABLE[idx]);
    let sbits = EXP_TABLE[idx + 1].wrapping_add(top);
    let r2 = r * r;
    let tmp = tail + r + r2 * (C2 + r * C3) + r2 * r2 * (C4 + r * C5);
    if abstop == 0 {
        return exp_special_case(tmp, sbits, ki);
    }
    let scale = f64::from_bits(sbits);
    scale + scale * tmp
}

fn exp_special_case(tmp: f64, sbits: u64, ki: u64) -> f64 {
    if ki & 0x8000_0000 == 0 {
        let scale = f64::from_bits(sbits.wrapping_sub(1009u64 << 52));
        return f64::from_bits(0x7f00000000000000) * (scale + scale * tmp);
    }
    let scale = f64::from_bits(sbits.wrapping_add(1022u64 << 52));
    let mut y = scale + scale * tmp;
    if y < 1.0 {
        let lo = scale - y + scale * tmp;
        let hi = 1.0 + y;
        let lo = 1.0 - hi + y + lo;
        y = (hi + lo) - 1.0;
        if y == 0.0 {
            y = 0.0;
        }
    }
    f64::from_bits(0x0010000000000000) * y
}

include!("glibc_log_data.rs");

fn log_data(i: usize) -> f64 {
    f64::from_bits(LOG_DATA[i])
}

/// `__log`, `e_log.c` without `__FP_FAST_FMA`: the reduction goes through `tab2`.
pub fn log(x: f64) -> f64 {
    const OFF: u64 = 0x3fe6000000000000;
    let ln2hi = log_data(0);
    let ln2lo = log_data(1);
    let a = |i: usize| log_data(2 + i);
    let b = |i: usize| log_data(7 + i);
    let mut ix = x.to_bits();
    let top = (ix >> 48) as u32;
    let lo_bound = (1.0 - f64::from_bits(0x3fb0000000000000)).to_bits();
    let hi_bound = (1.0 + f64::from_bits(0x3fb0900000000000)).to_bits();
    if ix.wrapping_sub(lo_bound) < hi_bound - lo_bound {
        if ix == 1.0f64.to_bits() {
            return 0.0;
        }
        let r = x - 1.0;
        let r2 = r * r;
        let r3 = r * r2;
        let mut y = r3
            * (b(1)
                + r * b(2)
                + r2 * b(3)
                + r3 * (b(4)
                    + r * b(5)
                    + r2 * b(6)
                    + r3 * (b(7) + r * b(8) + r2 * b(9) + r3 * b(10))));
        let w = r * f64::from_bits(0x41a0000000000000);
        let rhi = r + w - w;
        let rlo = r - rhi;
        let w = rhi * rhi * b(0);
        let hi = r + w;
        let mut lo = r - hi + w;
        lo += b(0) * rlo * (rhi + r);
        y += lo;
        y += hi;
        return y;
    }
    if top.wrapping_sub(0x0010) >= 0x7ff0 - 0x0010 {
        if ix << 1 == 0 {
            return f64::NEG_INFINITY;
        }
        if ix == f64::INFINITY.to_bits() {
            return x;
        }
        if top & 0x8000 != 0 || top & 0x7ff0 == 0x7ff0 {
            return f64::NAN;
        }
        ix = (x * f64::from_bits(0x4330000000000000)).to_bits();
        ix = ix.wrapping_sub(52u64 << 52);
    }
    let tmp = ix.wrapping_sub(OFF);
    let i = ((tmp >> 45) % 128) as usize;
    let k = (tmp as i64) >> 52;
    let iz = ix.wrapping_sub(tmp & (0xfffu64 << 52));
    let invc = log_data(18 + 2 * i);
    let logc = log_data(18 + 2 * i + 1);
    let chi = log_data(274 + 2 * i);
    let clo = log_data(274 + 2 * i + 1);
    let z = f64::from_bits(iz);
    let r = (z - chi - clo) * invc;
    let kd = k as f64;
    let w = kd * ln2hi + logc;
    let hi = w + r;
    let lo = w - hi + r + kd * ln2lo;
    let r2 = r * r;
    lo + r2 * a(0) + r * r2 * (a(1) + r * a(2) + r2 * (a(3) + r * a(4))) + hi
}

include!("glibc_pow_log_data.rs");

/// `__pow`, `e_pow.c` without `__FP_FAST_FMA`: `log_inline` splits `z` and `y` Dekker-style, then
/// `exp_inline` adds the log's tail. Exact for `y == 0`.
// shortcut: only a positive normal `x` with `y == 0` or `2^-65 <= |y| < 2^63` is ported (the
// tracker's `lam ** k`); the rest of `__pow`'s special-case branch panics. Port it for a caller
// that needs it.
pub fn pow(x: f64, y: f64) -> f64 {
    if y == 0.0 {
        return 1.0;
    }
    assert!(
        top12(x).wrapping_sub(1) < 0x7ff - 1
            && (top12(y) & 0x7ff).wrapping_sub(0x3be) < 0x43e - 0x3be,
        "pow({x:e}, {y:e}) is outside the ported domain"
    );
    const OFF: u64 = 0x3fe6955500000000;
    let d = |i: usize| f64::from_bits(POW_LOG_DATA[i]);
    let a = |i: usize| d(2 + i);
    let (ix, iy) = (x.to_bits(), y.to_bits());

    // log_inline
    let tmp = ix.wrapping_sub(OFF);
    let i = ((tmp >> 45) % 128) as usize;
    let k = (tmp as i64) >> 52;
    let iz = ix.wrapping_sub(tmp & (0xfffu64 << 52));
    let z = f64::from_bits(iz);
    let kd = k as f64;
    let (invc, logc, logctail) = (d(9 + 4 * i), d(9 + 4 * i + 2), d(9 + 4 * i + 3));
    let zhi = f64::from_bits(iz.wrapping_add(1 << 31) & (u64::MAX << 32));
    let zlo = z - zhi;
    let rhi = zhi * invc - 1.0;
    let rlo = zlo * invc;
    let r = rhi + rlo;
    let t1 = kd * d(0) + logc;
    let t2 = t1 + r;
    let lo1 = kd * d(1) + logctail;
    let lo2 = t1 - t2 + r;
    let ar = a(0) * r;
    let ar2 = r * ar;
    let ar3 = r * ar2;
    let arhi = a(0) * rhi;
    let arhi2 = rhi * arhi;
    let hi = t2 + arhi2;
    let lo3 = rlo * (ar + arhi);
    let lo4 = t2 - hi + arhi2;
    let p = ar3 * (a(1) + r * a(2) + ar2 * (a(3) + r * a(4) + ar2 * (a(5) + r * a(6))));
    let lo = lo1 + lo2 + lo3 + lo4 + p;
    let log_hi = hi + lo;
    let log_lo = hi - log_hi + lo;

    // y * log(x) as ehi + elo
    let yhi = f64::from_bits(iy & (u64::MAX << 27));
    let ylo = y - yhi;
    let lhi = f64::from_bits(log_hi.to_bits() & (u64::MAX << 27));
    let llo = log_hi - lhi + log_lo;
    let ehi = yhi * lhi;
    let elo = ylo * lhi + y * llo;

    // exp_inline(ehi, elo, 0)
    const INV_LN2_N: f64 = f64::from_bits(0x40671547652b82fe);
    const NEG_LN2_HI_N: f64 = f64::from_bits(0xbf762e42fefa0000);
    const NEG_LN2_LO_N: f64 = f64::from_bits(0xbd0cf79abc9e3b3a);
    const SHIFT: f64 = f64::from_bits(0x4338000000000000);
    const C2: f64 = f64::from_bits(0x3fdffffffffffdbd);
    const C3: f64 = f64::from_bits(0x3fc555555555543c);
    const C4: f64 = f64::from_bits(0x3fa55555cf172b91);
    const C5: f64 = f64::from_bits(0x3f81111167a4d017);
    let tiny = top12(f64::from_bits(0x3c90000000000000));
    let mut abstop = top12(ehi) & 0x7ff;
    if abstop.wrapping_sub(tiny) >= top12(512.0) - tiny {
        if abstop.wrapping_sub(tiny) >= 0x8000_0000 {
            return 1.0 + ehi;
        }
        if abstop >= top12(1024.0) {
            return if ehi.to_bits() >> 63 != 0 {
                0.0
            } else {
                f64::INFINITY
            };
        }
        abstop = 0;
    }
    let z = INV_LN2_N * ehi;
    let kd = z + SHIFT;
    let ki = kd.to_bits();
    let kd = kd - SHIFT;
    let mut r = ehi + kd * NEG_LN2_HI_N + kd * NEG_LN2_LO_N;
    r += elo;
    let idx = 2 * (ki % 128) as usize;
    let top = ki << 45;
    let tail = f64::from_bits(EXP_TABLE[idx]);
    let sbits = EXP_TABLE[idx + 1].wrapping_add(top);
    let r2 = r * r;
    let tmp = tail + r + r2 * (C2 + r * C3) + r2 * r2 * (C4 + r * C5);
    if abstop == 0 {
        return exp_special_case(tmp, sbits, ki);
    }
    let scale = f64::from_bits(sbits);
    scale + scale * tmp
}

fn high_word(x: f64) -> u32 {
    (x.to_bits() >> 32) as u32
}

fn with_high_word(x: f64, high: u32) -> f64 {
    f64::from_bits((u64::from(high) << 32) | (x.to_bits() & 0xffff_ffff))
}

/// `__log1p`, glibc's `s_log1p.c` (fdlibm with its polynomial split four ways).
pub fn log1p(x: f64) -> f64 {
    const LN2_HI: f64 = 6.93147180369123816490e-01;
    const LN2_LO: f64 = 1.90821492927058770002e-10;
    const LP: [f64; 8] = [
        0.0,
        6.666666666666735130e-01,
        3.999999999940941908e-01,
        2.857142874366239149e-01,
        2.222219843214978396e-01,
        1.818357216161805012e-01,
        1.531383769920937332e-01,
        1.479819860511658591e-01,
    ];
    let hx = high_word(x) as i32;
    let ax = hx & 0x7fff_ffff;
    let mut k = 1i32;
    let mut f = 0.0;
    let mut c = 0.0;
    let mut hu: i32 = 0;
    if hx < 0x3FDA827A {
        if ax >= 0x3ff00000 {
            return if x == -1.0 {
                f64::NEG_INFINITY
            } else {
                f64::NAN
            };
        }
        if ax < 0x3e200000 {
            if ax < 0x3c900000 {
                return x;
            }
            return x - x * x * 0.5;
        }
        if hx > 0 || hx <= 0xbfd2bec3u32 as i32 {
            k = 0;
            f = x;
            hu = 1;
        }
    } else if hx >= 0x7ff00000 {
        return x + x;
    }
    if k != 0 {
        let mut u;
        if hx < 0x43400000 {
            u = 1.0 + x;
            hu = high_word(u) as i32;
            k = (hu >> 20) - 1023;
            c = if k > 0 { 1.0 - (u - x) } else { x - (u - 1.0) };
            c /= u;
        } else {
            u = x;
            hu = high_word(u) as i32;
            k = (hu >> 20) - 1023;
            c = 0.0;
        }
        hu &= 0x000fffff;
        if hu < 0x6a09e {
            u = with_high_word(u, (hu | 0x3ff00000) as u32);
        } else {
            k += 1;
            u = with_high_word(u, (hu | 0x3fe00000) as u32);
            hu = (0x00100000 - hu) >> 2;
        }
        f = u - 1.0;
    }
    let hfsq = 0.5 * f * f;
    let kd = f64::from(k);
    if hu == 0 {
        if f == 0.0 {
            if k == 0 {
                return 0.0;
            }
            c += kd * LN2_LO;
            return kd * LN2_HI + c;
        }
        let r = hfsq * (1.0 - 0.66666666666666666 * f);
        if k == 0 {
            return f - r;
        }
        return kd * LN2_HI - ((r - (kd * LN2_LO + c)) - f);
    }
    let s = f / (2.0 + f);
    let z = s * s;
    let r1 = z * LP[1];
    let z2 = z * z;
    let r2 = LP[2] + z * LP[3];
    let z4 = z2 * z2;
    let r3 = LP[4] + z * LP[5];
    let z6 = z4 * z2;
    let r4 = LP[6] + z * LP[7];
    let r = r1 + z2 * r2 + z4 * r3 + z6 * r4;
    if k == 0 {
        return f - (hfsq - s * (hfsq + r));
    }
    kd * LN2_HI - ((hfsq - (s * (hfsq + r) + (kd * LN2_LO + c))) - f)
}

/// `__expm1`, glibc's `s_expm1.c` (fdlibm with its polynomial split three ways).
pub fn expm1(x: f64) -> f64 {
    const O_THRESHOLD: f64 = 7.09782712893383973096e+02;
    const LN2_HI: f64 = 6.93147180369123816490e-01;
    const LN2_LO: f64 = 1.90821492927058770002e-10;
    const INVLN2: f64 = std::f64::consts::LOG2_E;
    const Q: [f64; 6] = [
        1.0,
        -3.33333333333331316428e-02,
        1.58730158725481460165e-03,
        -7.93650757867487942473e-05,
        4.00821782732936239552e-06,
        -2.01099218183624371326e-07,
    ];
    let mut x = x;
    let mut hx = high_word(x);
    let negative = hx & 0x8000_0000 != 0;
    hx &= 0x7fff_ffff;
    if hx >= 0x4043687A {
        if hx >= 0x40862E42 {
            if hx >= 0x7ff00000 {
                if (hx & 0xfffff) | (x.to_bits() as u32) != 0 {
                    return x + x;
                }
                return if negative { -1.0 } else { x };
            }
            if x > O_THRESHOLD {
                return f64::INFINITY;
            }
        }
        if negative {
            return 1.0e-300 - 1.0;
        }
    }
    let k: i32;
    let mut c = 0.0;
    if hx > 0x3fd62e42 {
        let (hi, lo);
        if hx < 0x3FF0A2B2 {
            if !negative {
                hi = x - LN2_HI;
                lo = LN2_LO;
                k = 1;
            } else {
                hi = x + LN2_HI;
                lo = -LN2_LO;
                k = -1;
            }
        } else {
            k = (INVLN2 * x + if negative { -0.5 } else { 0.5 }) as i32;
            let t = f64::from(k);
            hi = x - t * LN2_HI;
            lo = t * LN2_LO;
        }
        x = hi - lo;
        c = (hi - x) - lo;
    } else if hx < 0x3c900000 {
        return x;
    } else {
        k = 0;
    }
    let hfx = 0.5 * x;
    let hxs = x * hfx;
    let r1 = 1.0 + hxs * Q[1];
    let h2 = hxs * hxs;
    let r2 = Q[2] + hxs * Q[3];
    let h4 = h2 * h2;
    let r3 = Q[4] + hxs * Q[5];
    let r1 = r1 + h2 * r2 + h4 * r3;
    let t = 3.0 - r1 * hfx;
    let mut e = hxs * ((r1 - t) / (6.0 - x * t));
    if k == 0 {
        return x - (x * e - hxs);
    }
    e = x * (e - c) - c;
    e -= hxs;
    if k == -1 {
        return 0.5 * (x - e) - 0.5;
    }
    if k == 1 {
        if x < -0.25 {
            return -2.0 * (e - (x + 0.5));
        }
        return 1.0 + 2.0 * (x - e);
    }
    if k <= -2 || k > 56 {
        let mut y = 1.0 - (e - x);
        if k == 1024 {
            y = y * 2.0 * f64::from_bits(0x7fe0000000000000);
        } else {
            y = with_high_word(y, high_word(y).wrapping_add((k << 20) as u32));
        }
        return y - 1.0;
    }
    let v = if k < 20 {
        let t = with_high_word(1.0, 0x3ff00000 - (0x200000 >> k));
        t - (e - x)
    } else {
        let t = with_high_word(1.0, ((0x3ff - k) << 20) as u32);
        x - (e + t) + 1.0
    };
    with_high_word(v, high_word(v).wrapping_add((k << 20) as u32))
}

/// `__erfc`, glibc's `s_erf.c`: fdlibm's coefficients, its polynomials split in pairs as glibc
/// evaluates them, and `__ieee754_exp`. Checked against the image's `erfc` on 600,000 points.
pub fn erfc(x: f64) -> f64 {
    const ERX: f64 = 8.45062911510467529297e-01;
    const PP0: f64 = 1.28379167095512558561e-01;
    const PP1: f64 = -3.25042107247001499370e-01;
    const PP2: f64 = -2.84817495755985104766e-02;
    const PP3: f64 = -5.77027029648944159157e-03;
    const PP4: f64 = -2.37630166566501626084e-05;
    const QQ1: f64 = 3.97917223959155352819e-01;
    const QQ2: f64 = 6.50222499887672944485e-02;
    const QQ3: f64 = 5.08130628187576562776e-03;
    const QQ4: f64 = 1.32494738004321644526e-04;
    const QQ5: f64 = -3.96022827877536812320e-06;
    const PA0: f64 = -2.36211856075265944077e-03;
    const PA1: f64 = 4.14856118683748331666e-01;
    const PA2: f64 = -3.72207876035701323847e-01;
    const PA3: f64 = 3.18346619901161753674e-01;
    const PA4: f64 = -1.10894694282396677476e-01;
    const PA5: f64 = 3.54783043256182359371e-02;
    const PA6: f64 = -2.16637559486879084300e-03;
    const QA1: f64 = 1.06420880400844228286e-01;
    const QA2: f64 = 5.40397917702171048937e-01;
    const QA3: f64 = 7.18286544141962662868e-02;
    const QA4: f64 = 1.26171219808761642112e-01;
    const QA5: f64 = 1.36370839120290507362e-02;
    const QA6: f64 = 1.19844998467991074170e-02;
    const RA0: f64 = -9.86494403484714822705e-03;
    const RA1: f64 = -6.93858572707181764372e-01;
    const RA2: f64 = -1.05586262253232909814e+01;
    const RA3: f64 = -6.23753324503260060396e+01;
    const RA4: f64 = -1.62396669462573470355e+02;
    const RA5: f64 = -1.84605092906711035994e+02;
    const RA6: f64 = -8.12874355063065934246e+01;
    const RA7: f64 = -9.81432934416914548592e+00;
    const SA1: f64 = 1.96512716674392571292e+01;
    const SA2: f64 = 1.37657754143519042600e+02;
    const SA3: f64 = 4.34565877475229228821e+02;
    const SA4: f64 = 6.45387271733267880336e+02;
    const SA5: f64 = 4.29008140027567833386e+02;
    const SA6: f64 = 1.08635005541779435134e+02;
    const SA7: f64 = 6.57024977031928170135e+00;
    const SA8: f64 = -6.04244152148580987438e-02;
    const RB0: f64 = -9.86494292470009928597e-03;
    const RB1: f64 = -7.99283237680523006574e-01;
    const RB2: f64 = -1.77579549177547519889e+01;
    const RB3: f64 = -1.60636384855821916062e+02;
    const RB4: f64 = -6.37566443368389627722e+02;
    const RB5: f64 = -1.02509513161107724954e+03;
    const RB6: f64 = -4.83519191608651397019e+02;
    const SB1: f64 = 3.03380607434824582924e+01;
    const SB2: f64 = 3.25792512996573918826e+02;
    const SB3: f64 = 1.53672958608443695994e+03;
    const SB4: f64 = 3.19985821950859553908e+03;
    const SB5: f64 = 2.55305040643316442583e+03;
    const SB6: f64 = 4.74528541206955367215e+02;
    const SB7: f64 = -2.24409524465858183362e+01;
    let hx = (x.to_bits() >> 32) as u32;
    let negative = hx >> 31 == 1;
    let ix = hx & 0x7fffffff;
    if ix >= 0x7ff00000 {
        return f64::from(u8::from(negative) * 2) + 1.0 / x;
    }
    if ix < 0x3feb0000 {
        if ix < 0x3c700000 {
            return 1.0 - x;
        }
        let z = x * x;
        let r1 = PP0 + z * PP1;
        let z2 = z * z;
        let r2 = PP2 + z * PP3;
        let z4 = z2 * z2;
        let s1 = 1.0 + z * QQ1;
        let s2 = QQ2 + z * QQ3;
        let s3 = QQ4 + z * QQ5;
        let r = r1 + z2 * r2 + z4 * PP4;
        let s = s1 + z2 * s2 + z4 * s3;
        let y = r / s;
        if negative || ix < 0x3fd00000 {
            return 1.0 - (x + x * y);
        }
        let r = x * y + (x - 0.5);
        return 0.5 - r;
    }
    if ix < 0x3ff40000 {
        let s = x.abs() - 1.0;
        let p1 = PA0 + s * PA1;
        let s2 = s * s;
        let q1 = 1.0 + s * QA1;
        let s4 = s2 * s2;
        let p2 = PA2 + s * PA3;
        let s6 = s4 * s2;
        let q2 = QA2 + s * QA3;
        let p3 = PA4 + s * PA5;
        let q3 = QA4 + s * QA5;
        let p = p1 + s2 * p2 + s4 * p3 + s6 * PA6;
        let q = q1 + s2 * q2 + s4 * q3 + s6 * QA6;
        return if negative {
            1.0 + (ERX + p / q)
        } else {
            (1.0 - ERX) - p / q
        };
    }
    if ix >= 0x403c0000 {
        return if negative {
            2.0 - 1e-300
        } else {
            1e-300 * 1e-300
        };
    }
    let x = x.abs();
    let s = 1.0 / (x * x);
    let (r, big_s) = if ix < 0x4006db6d {
        let r1 = RA0 + s * RA1;
        let s2 = s * s;
        let t1 = 1.0 + s * SA1;
        let s4 = s2 * s2;
        let r2 = RA2 + s * RA3;
        let s6 = s4 * s2;
        let t2 = SA2 + s * SA3;
        let s8 = s4 * s4;
        let r3 = RA4 + s * RA5;
        let t3 = SA4 + s * SA5;
        let r4 = RA6 + s * RA7;
        let t4 = SA6 + s * SA7;
        (
            r1 + s2 * r2 + s4 * r3 + s6 * r4,
            t1 + s2 * t2 + s4 * t3 + s6 * t4 + s8 * SA8,
        )
    } else {
        if negative && ix >= 0x40180000 {
            return 2.0 - 1e-300;
        }
        let r1 = RB0 + s * RB1;
        let s2 = s * s;
        let t1 = 1.0 + s * SB1;
        let s4 = s2 * s2;
        let r2 = RB2 + s * RB3;
        let s6 = s4 * s2;
        let t2 = SB2 + s * SB3;
        let r3 = RB4 + s * RB5;
        let t3 = SB4 + s * SB5;
        let t4 = SB6 + s * SB7;
        (
            r1 + s2 * r2 + s4 * r3 + s6 * RB6,
            t1 + s2 * t2 + s4 * t3 + s6 * t4,
        )
    };
    let z = f64::from_bits(x.to_bits() & 0xffffffff00000000);
    let r = exp(-z * z - 0.5625) * exp((z - x) * (z + x) + r / big_s);
    if negative {
        2.0 - r / x
    } else {
        r / x
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// numpy's answers in the image, written by `probe_gcnv_libm.py` to `$GCNV_LIBM_VECTORS`.
    fn against_numpy(name: &str, f: fn(f64) -> f64) {
        let Ok(dir) = std::env::var("GCNV_LIBM_VECTORS") else {
            return;
        };
        let read = |suffix: &str| -> Vec<f64> {
            std::fs::read(format!("{dir}/{name}.{suffix}"))
                .unwrap()
                .chunks(8)
                .map(|b| f64::from_le_bytes(b.try_into().unwrap()))
                .collect()
        };
        let (inputs, outputs) = (read("in"), read("out"));
        let wrong: Vec<_> = inputs
            .iter()
            .zip(&outputs)
            .filter(|(x, y)| f(**x).to_bits() != y.to_bits())
            .take(5)
            .collect();
        assert!(
            wrong.is_empty(),
            "{name}: {} points, first {wrong:?}",
            inputs.len()
        );
    }

    /// `(x, y, x ** y)` from numpy in the frozen image: the tracker's `lam ** k` wherever it is not
    /// the correctly rounded power, then random bases and exponents, subnormal results included.
    #[test]
    fn pow_is_glibcs() {
        let cases: [(u64, u64, u64); 17] = [
            (0x3fef6bed38cd377d, 0x4034000000000000, 0x3fe637ea42b153e2),
            (0x3feff4a6be86b754, 0x4043000000000000, 0x3fee5b9f35783472),
            (0x3feffa52de61c11f, 0x406cc00000000000, 0x3feb48c8f7f24cae),
            (0x3feffd294ef59e0a, 0x407eb00000000000, 0x3feafe24ca68fc28),
            (0x3feffd294ef59e0a, 0x409a7c0000000000, 0x3fe1c8adcd88e77e),
            (0x3feffedd4b0bfa80, 0x4085a80000000000, 0x3fed119d63e80ea6),
            (0x3feffedd4b0bfa80, 0x4087700000000000, 0x3fecd70b35cd6306),
            (0x3feffedd4b0bfa80, 0x4093380000000000, 0x3feafbbfcf2fce42),
            (0x3feffedd4b0bfa80, 0x40b0d80000000000, 0x3fe199e6bc3a8bea),
            (0x42227b56b3a647d8, 0x3fe915d46e149150, 0x41a840cac768f166),
            (0x40654f3fb7be3af6, 0x404b800000000000, 0x596ab2760071ab68),
            (0x40a1c8d46654b30c, 0x4000c06a237e980a, 0x41646f1f3309b4a7),
            (0x40005e8e78122e6c, 0xbfee5345e45a3500, 0x3fe03c700f89b8df),
            (0x3fcb2499a405a577, 0xbfb253d481530400, 0x3ff1e0ff65087f49),
            (0x40e18b38221d213a, 0xc051608917a7aa78, 0x000000000046655e),
            (0x3ee190bdb6b3e3bf, 0x404f7ad9e207fc00, 0x00000000000011e8),
            (0x3dd9c5481cc4dc59, 0xc058e24b9b1ae22a, 0x7ff0000000000000),
        ];
        for (x, y, want) in cases {
            let (x, y) = (f64::from_bits(x), f64::from_bits(y));
            assert_eq!(pow(x, y).to_bits(), want, "pow({x:e}, {y:e})");
        }
        assert_eq!(pow(0.5, 0.0), 1.0);
    }

    /// `(x, erfc(x))` from the image's libm, through each of `s_erf.c`'s branches.
    #[test]
    fn erfc_is_glibcs() {
        let cases: [(u64, u64); 19] = [
            (0x0000000000000000, 0x3ff0000000000000),
            (0x01a56e1fc2f8f359, 0x3ff0000000000000),
            (0x3e20000000000000, 0x3feffffffedf228b),
            (0x3fd3333333333333, 0x3fe57be3bbf10af8),
            (0xbfe6666666666666, 0x3ffad846108b8b23),
            (0x3fe6a09e60000000, 0x3fd44ed0c4615176),
            (0x3feb000000000000, 0x3fcdcb8cae2d747e),
            (0x3ff0000000000000, 0x3fc4226162fbddd5),
            (0xbff3333333333333, 0x3ffe90a563d96834),
            (0x3ff4000000000000, 0x3fb3bcd133aa0ffc),
            (0x4000000000000000, 0x3f7328f5ec350e66),
            (0xc004000000000000, 0x3ffffe5547a64df5),
            (0x4006db22d0e56042, 0x3f0bf99fdb3a2132),
            (0x4008000000000000, 0x3ef729df65034229),
            (0x4016000000000000, 0x3d009182b326b229),
            (0x4024000000000000, 0x36a7d8a7f2a8a2d0),
            (0x403be66666666666, 0x0000000000000000),
            (0x403c000000000000, 0x0000000000000000),
            (0xc03e000000000000, 0x4000000000000000),
        ];
        for (x, want) in cases {
            let x = f64::from_bits(x);
            assert_eq!(erfc(x).to_bits(), want, "erfc({x:e})");
        }
    }

    #[test]
    fn exp_is_glibcs() {
        against_numpy("exp", exp);
    }

    #[test]
    fn log_is_glibcs() {
        against_numpy("log", log);
    }

    #[test]
    fn log1p_is_glibcs() {
        against_numpy("log1p", log1p);
    }

    #[test]
    fn expm1_is_glibcs() {
        against_numpy("expm1", expm1);
    }
}
