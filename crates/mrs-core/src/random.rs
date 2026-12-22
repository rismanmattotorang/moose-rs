// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The random numbers of MOOSE (`MooseRandom.h`): the Mersenne Twister MT19937 of Matsumoto and
//! Nishimura with their seeding of 2002, so that a seed gives the same sequence as upstream.

const N: usize = 624;

#[derive(Clone, Debug)]
pub struct Random {
    state: [u32; N],
    next: usize,
}

impl Random {
    pub fn new(seed: u32) -> Self {
        let mut state = [seed; N];
        for i in 1..N {
            let last = state[i - 1];
            state[i] = (last ^ (last >> 30))
                .wrapping_mul(1_812_433_253)
                .wrapping_add(i as u32);
        }
        Self { state, next: N }
    }

    /// The next 32 random bits.
    pub fn bits(&mut self) -> u32 {
        if self.next == N {
            for i in 0..N {
                let y = (self.state[i] & 0x8000_0000) | (self.state[(i + 1) % N] & 0x7fff_ffff);
                let odd = if y & 1 == 1 { 0x9908_b0df } else { 0 };
                self.state[i] = self.state[(i + 397) % N] ^ (y >> 1) ^ odd;
            }
            self.next = 0;
        }
        let mut y = self.state[self.next];
        self.next += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^ (y >> 18)
    }

    /// The next number in `[0, 1)`, from 64 random bits.
    pub fn real(&mut self) -> f64 {
        let high = u64::from(self.bits()) << 32;
        (high | u64::from(self.bits())) as f64 / 18_446_744_073_709_551_616.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The C++ standard (rand.predef) requires this value of `std::mt19937`.
    #[test]
    fn ten_thousandth_number() {
        let mut r = Random::new(5489);
        let last = (0..10_000).map(|_| r.bits()).last();
        assert_eq!(last, Some(4_123_659_995));
    }
}
