//! Spark 3.5.0's `RangePartitioner`: the sketch, the resample of an imbalanced partition and
//! `determineBounds`, with the random streams they draw from.
//!
//! The bounds decide which reads share a part, so with `--sharded-output` they are the part files
//! themselves, and in a single file they are where the `.sbi` offsets restart. The seeds mix in the
//! id of the RDD being sketched, which the caller supplies: it is a count of the RDDs the tool built
//! before, measured on the reference.

/// `scala.util.hashing.byteswap32`.
pub fn byteswap32(v: i32) -> i32 {
    const PHI: i32 = 0x9e37_75cd_u32 as i32;
    v.wrapping_mul(PHI).swap_bytes().wrapping_mul(PHI)
}

/// `scala.util.hashing.MurmurHash3.bytesHash`.
fn bytes_hash(data: &[u8], seed: i32) -> i32 {
    let mix_last = |h: i32, k: i32| -> i32 {
        let k = k.wrapping_mul(0xcc9e_2d51_u32 as i32).rotate_left(15);
        h ^ k.wrapping_mul(0x1b87_3593)
    };
    let mut h = seed;
    let (chunks, tail) = data.as_chunks::<4>();
    for chunk in chunks {
        let k = i32::from_le_bytes(*chunk);
        h = mix_last(h, k)
            .rotate_left(13)
            .wrapping_mul(5)
            .wrapping_add(0xe654_6b64_u32 as i32);
    }
    if !tail.is_empty() {
        let mut k = 0i32;
        for (at, byte) in tail.iter().enumerate() {
            k ^= i32::from(*byte) << (8 * at);
        }
        h = mix_last(h, k);
    }
    let mut h = (h ^ data.len() as i32) as u32;
    h ^= h >> 16;
    h = h.wrapping_mul(0x85eb_ca6b);
    h ^= h >> 13;
    h = h.wrapping_mul(0xc2b2_ae35);
    h ^= h >> 16;
    h as i32
}

/// `org.apache.spark.util.random.XORShiftRandom`, as far as `nextDouble`.
pub struct XorShiftRandom {
    seed: i64,
}

impl XorShiftRandom {
    pub fn new(init: i64) -> Self {
        // `hashSeed`: the seed's eight big-endian bytes hashed twice.
        let bytes = init.to_be_bytes();
        let low = bytes_hash(&bytes, 0x3c07_4a61);
        let high = bytes_hash(&bytes, low);
        XorShiftRandom {
            seed: (i64::from(high) << 32) | (i64::from(low) & 0xffff_ffff),
        }
    }

    fn next(&mut self, bits: u32) -> i64 {
        let mut next = self.seed ^ (self.seed << 21);
        next ^= ((next as u64) >> 35) as i64;
        next ^= next << 4;
        self.seed = next;
        next & ((1i64 << bits) - 1)
    }

    /// `java.util.Random.nextDouble` over this `next`.
    pub fn next_double(&mut self) -> f64 {
        let value = (self.next(26) << 27) + self.next(27);
        value as f64 * (1.0 / (1u64 << 53) as f64)
    }
}

/// `java.util.Random(seed).nextLong()`, `count` times: the seeds `PartitionwiseSampledRDD` hands
/// each partition it samples.
fn java_random_longs(seed: i64, count: usize) -> Vec<i64> {
    const MULTIPLIER: i64 = 0x5_DEEC_E66D;
    const MASK: i64 = (1 << 48) - 1;
    let mut state = (seed ^ MULTIPLIER) & MASK;
    let mut next = |bits: u32| -> i64 {
        state = (state.wrapping_mul(MULTIPLIER).wrapping_add(0xB)) & MASK;
        i64::from((state >> (48 - bits)) as i32)
    };
    (0..count)
        .map(|_| (next(32) << 32).wrapping_add(next(32)))
        .collect()
}

/// `SamplingUtils.reservoirSampleAndCount`: the sample and how many items there were.
pub fn reservoir_sample_and_count<T>(
    input: impl Iterator<Item = T>,
    k: usize,
    seed: i64,
) -> (Vec<T>, u64) {
    let mut input = input;
    let mut reservoir: Vec<T> = input.by_ref().take(k).collect();
    if reservoir.len() < k {
        let n = reservoir.len() as u64;
        return (reservoir, n);
    }
    let mut seen = k as u64;
    let mut random = XorShiftRandom::new(seed);
    for item in input {
        seen += 1;
        // A long chosen uniformly from [0, seen).
        let replacement = (random.next_double() * seen as f64) as u64;
        if replacement < k as u64 {
            reservoir[replacement as usize] = item;
        }
    }
    (reservoir, seen)
}

/// What the sketch of one input partition gives back.
pub struct Sketch<T> {
    pub count: u64,
    pub sample: Vec<T>,
}

/// The layout the sketch is drawn for: `partitions` output partitions over `inputs` input
/// partitions of an RDD whose id is `rdd_id`.
#[derive(Debug, Clone, Copy)]
pub struct RangeLayout {
    pub partitions: usize,
    pub inputs: usize,
    pub rdd_id: i32,
}

impl RangeLayout {
    /// `sampleSize`: twenty points an output partition, capped at a million.
    fn sample_size(&self) -> f64 {
        (20.0 * self.partitions as f64).min(1e6)
    }

    /// `sampleSizePerPartition`.
    pub fn per_partition(&self) -> usize {
        (3.0 * self.sample_size() / self.inputs as f64).ceil() as usize
    }

    /// The sketch of input partition `index`, over its keys in order.
    pub fn sketch<T>(&self, index: usize, keys: impl Iterator<Item = T>) -> Sketch<T> {
        let seed = byteswap32(index as i32 ^ (self.rdd_id << 16));
        let (sample, count) =
            reservoir_sample_and_count(keys, self.per_partition(), i64::from(seed));
        Sketch { count, sample }
    }

    /// `fraction`: the sampling probability the resample draws with.
    fn fraction(&self, total: u64) -> f64 {
        (self.sample_size() / total.max(1) as f64).min(1.0)
    }

    /// The input partitions whose sketch held too few of their keys, which are sampled again.
    pub fn imbalanced<T>(&self, sketches: &[Sketch<T>]) -> Vec<usize> {
        if self.partitions <= 1 {
            return Vec::new();
        }
        let total: u64 = sketches.iter().map(|sketch| sketch.count).sum();
        let fraction = self.fraction(total);
        (0..sketches.len())
            .filter(|at| fraction * sketches[*at].count as f64 > self.per_partition() as f64)
            .collect()
    }

    /// The resample of imbalanced partition `index` (one of [`Self::imbalanced`]), over its keys
    /// in order: `sample(withReplacement = false, fraction, byteswap32(-id - 1))` over the
    /// partitions kept, each seeded from a `java.util.Random` in their order. The id there is the
    /// pair RDD's, the one before `rdd.map(_._1)` that [`Self::rdd_id`] names.
    pub fn resample<T>(
        &self,
        imbalanced: &[usize],
        index: usize,
        total: u64,
        keys: impl Iterator<Item = T>,
    ) -> Vec<T> {
        let fraction = self.fraction(total);
        let rank = imbalanced.iter().position(|at| *at == index).unwrap();
        let seed = i64::from(byteswap32(-(self.rdd_id - 1) - 1));
        let mut random = XorShiftRandom::new(java_random_longs(seed, rank + 1)[rank]);
        if fraction >= 1.0 {
            return keys.collect();
        }
        if fraction > 0.4 {
            return keys.filter(|_| random.next_double() <= fraction).collect();
        }
        // `GapSampling`: drop a geometric count of keys, keep one, draw again.
        let lnq = jmath::strict_math::log1p(-fraction);
        let mut gap = || {
            (gatk_engine::natural_log_utils::java_math_log(random.next_double().max(5e-11)) / lnq)
                as i32
        };
        let mut dropping = gap();
        let mut kept = Vec::new();
        for key in keys {
            if dropping > 0 {
                dropping -= 1;
            } else {
                kept.push(key);
                dropping = gap();
            }
        }
        kept
    }

    /// `determineBounds` over the sketches and the resamples, in input partition order.
    pub fn bounds<T: Clone>(
        &self,
        sketches: Vec<Sketch<T>>,
        resampled: Vec<T>,
        compare: impl Fn(&T, &T) -> std::cmp::Ordering,
    ) -> Vec<T> {
        if self.partitions <= 1 {
            return Vec::new();
        }
        let total: u64 = sketches.iter().map(|sketch| sketch.count).sum();
        if total == 0 {
            return Vec::new();
        }
        let fraction = self.fraction(total);
        let mut candidates: Vec<(T, f32)> = Vec::new();
        for sketch in sketches {
            if fraction * sketch.count as f64 > self.per_partition() as f64 {
                continue;
            }
            let weight = (sketch.count as f64 / sketch.sample.len() as f64) as f32;
            candidates.extend(sketch.sample.into_iter().map(|key| (key, weight)));
        }
        let weight = (1.0 / fraction) as f32;
        candidates.extend(resampled.into_iter().map(|key| (key, weight)));
        let partitions = self.partitions.min(candidates.len());
        // `sortBy`, stable.
        candidates.sort_by(|a, b| compare(&a.0, &b.0));
        let total_weight: f64 = candidates
            .iter()
            .map(|(_, weight)| f64::from(*weight))
            .sum();
        let step = total_weight / partitions as f64;
        let mut cumulative = 0.0f64;
        let mut target = step;
        let mut bounds: Vec<T> = Vec::new();
        for (key, weight) in candidates {
            if bounds.len() + 1 >= partitions {
                break;
            }
            cumulative += f64::from(weight);
            if cumulative >= target
                && bounds
                    .last()
                    .is_none_or(|previous| compare(&key, previous).is_gt())
            {
                bounds.push(key);
                target += step;
            }
        }
        bounds
    }
}

/// `RangePartitioner.getPartition`: the first bound the key is not greater than.
pub fn partition_of<T>(
    bounds: &[T],
    key: &T,
    compare: impl Fn(&T, &T) -> std::cmp::Ordering,
) -> usize {
    bounds.partition_point(|bound| compare(key, bound).is_gt())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values printed by Spark 3.5.0 in the GATK 4.7.0.0 jar.
    #[test]
    fn byteswap32_is_scalas() {
        for (v, expected) in [
            (0, 0),
            (1, -1875198074),
            (7, -930028169),
            (14 << 16, -1990967939),
            (3 ^ (40 << 16), -1710574374),
            (-15, 819812082),
            (-41, 111462997),
        ] {
            assert_eq!(byteswap32(v), expected, "{v}");
        }
    }

    #[test]
    fn xorshift_doubles_are_sparks() {
        for (seed, bits) in [
            (
                0i64,
                [
                    4605025152927673676u64,
                    4602889762606255346,
                    4591534916448435784,
                    4599370024383289114,
                ],
            ),
            (
                -1,
                [
                    4599130454888664460,
                    4599456727244746324,
                    4606320279800079495,
                    4606389448410350615,
                ],
            ),
            (
                556314383,
                [
                    4600766756433090418,
                    4604366864267995013,
                    4601531761638258588,
                    4603307860056096237,
                ],
            ),
        ] {
            let mut random = XorShiftRandom::new(seed);
            for expected in bits {
                assert_eq!(random.next_double().to_bits(), expected, "{seed}");
            }
        }
    }

    #[test]
    fn java_random_longs_are_javas() {
        assert_eq!(
            java_random_longs(-15, 2),
            vec![4977640818929970819, 5844408434312521562]
        );
    }

    #[test]
    fn bounds_skip_equal_keys() {
        let layout = RangeLayout {
            partitions: 3,
            inputs: 1,
            rdd_id: 0,
        };
        let sketch = layout.sketch(0, [1, 1, 1, 1, 2, 3].into_iter());
        assert_eq!(sketch.count, 6);
        let bounds = layout.bounds(vec![sketch], Vec::new(), |a: &i32, b| a.cmp(b));
        assert_eq!(bounds, vec![1, 2]);
        assert_eq!(partition_of(&bounds, &1, |a: &i32, b| a.cmp(b)), 0);
        assert_eq!(partition_of(&bounds, &3, |a: &i32, b| a.cmp(b)), 2);
    }
}
