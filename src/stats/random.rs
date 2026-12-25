//! Random numbers that are the same in every run and on every machine.

/// The generator SplitMix64 (Steele, Lea and Flood, OOPSLA 2014): from
/// the same seed, the same numbers.
#[derive(Debug, Clone)]
pub struct Random(u64);

impl Random {
    pub fn from_seed(seed: u64) -> Self {
        Random(seed)
    }

    /// The next 64 random bits.
    pub fn bits(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A number from 0 up to, and not including, 1.
    pub fn share(&mut self) -> f64 {
        (self.bits() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// One of the places of `weights`, each drawn as often as its share
    /// of `total`, their sum. A place without weight is never drawn as
    /// long as another has some.
    pub fn place(&mut self, weights: &[f64], total: f64) -> usize {
        let mut left = self.share() * total;
        let mut last = 0;
        for (at, &weight) in weights.iter().enumerate() {
            if weight > 0.0 {
                last = at;
                left -= weight;
                if left < 0.0 {
                    return at;
                }
            }
        }
        // The last digits of the sum: the last place with any weight.
        last
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_numbers_are_those_of_the_published_generator() {
        // The first three numbers of SplitMix64 from the seed 1234567, as
        // its authors' reference code gives them.
        let mut random = Random::from_seed(1_234_567);
        assert_eq!(
            [random.bits(), random.bits(), random.bits()],
            [
                6_457_827_717_110_365_317,
                3_203_168_211_198_807_973,
                9_817_491_932_198_370_423
            ]
        );
        assert!((0..1_000).all(|_| (0.0..1.0).contains(&random.share())));
    }

    #[test]
    fn a_place_is_drawn_as_often_as_its_weight_says() {
        let mut random = Random::from_seed(1);
        let mut drawn = [0usize; 4];
        for _ in 0..100_000 {
            drawn[random.place(&[1.0, 0.0, 3.0, 0.0], 4.0)] += 1;
        }
        assert_eq!((drawn[1], drawn[3]), (0, 0));
        // A quarter of a hundred thousand, within four standard errors.
        assert!(
            (drawn[0] as f64 - 25_000.0).abs() < 4.0 * 137.0,
            "{drawn:?}"
        );
        // A total that is a hair more than the sum leads to no place
        // without weight.
        assert_eq!(Random(0).place(&[0.0, 1.0, 0.0], 1.0), 1);
    }
}
