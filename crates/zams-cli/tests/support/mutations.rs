use std::panic::{catch_unwind, UnwindSafe};

// Separate streams so adding a case never changes another format's corpus.
pub(super) struct Rng(pub(super) u64);
impl Rng {
    pub(super) fn index(&mut self, n: usize) -> usize {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 % n as u64) as usize
    }

    pub(super) fn perturb(&mut self, seed: &str) -> String {
        let mut s: Vec<_> = seed.chars().collect();
        let alphabet = [
            'µ', 'λ', '🦀', '\0', '\t', ' ', '+', '-', '*', '(', ')', '{', '}', '=', '[', 'e', '9',
            ',', '"', '\\',
        ];
        for _ in 0..=self.index(6) {
            let i = self.index(s.len() + 1);
            match self.index(5) {
                0 if i < s.len() => {
                    s.remove(i);
                }
                1 => s.truncate(i),
                _ => s.insert(i, alphabet[self.index(alphabet.len())]),
            }
        }
        s.into_iter().collect()
    }
}

// Keep file creation and generator assertions outside the unwind boundary.
pub(super) fn reject<T, E: std::fmt::Display>(
    i: usize,
    input: impl std::fmt::Debug,
    parse: impl FnOnce() -> std::result::Result<T, E> + UnwindSafe,
) {
    match catch_unwind(parse) {
        Ok(Err(e)) => assert!(!e.to_string().is_empty(), "empty error at {i}: {input:?}"),
        Ok(Ok(_)) => panic!("accepted malformed case {i}: {input:?}"),
        Err(_) => panic!("parser panicked at case {i}: {input:?}"),
    }
}
