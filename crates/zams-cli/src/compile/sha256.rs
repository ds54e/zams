//! SHA-256 as specified in FIPS 180-4, sections 5.1.1, 5.3.3 and 6.2.2.
use std::fmt::Write;
use std::io::{self, Read};

const INITIAL: [u32; 8] = [
    0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19,
];

const K: [u32; 64] = [
    0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
    0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
    0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
    0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7, 0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
    0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
    0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
    0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
    0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2,
];

// Model receipt verification hashes the entire OSDI binary on startup.
// SHA-NI advances two rounds at once using the ABEF and CDGH halves.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "sha,ssse3,sse4.1")]
fn compress_sha(state: &mut [u32; 8], block: &[u8; 64]) {
    use std::arch::x86_64::*;
    let [a, b, c, d, e, f, g, h] = state.map(|v| v as i32);
    let mut abef = _mm_set_epi32(a, b, e, f);
    let mut cdgh = _mm_set_epi32(c, d, g, h);
    let mut words = [_mm_setzero_si128(); 4];
    for (i, bytes) in block.as_chunks::<16>().0.iter().enumerate() {
        let [w, x, y, z] = bytes.as_chunks::<4>().0 else {
            unreachable!()
        };
        words[i] = _mm_setr_epi32(
            i32::from_be_bytes(*w),
            i32::from_be_bytes(*x),
            i32::from_be_bytes(*y),
            i32::from_be_bytes(*z),
        );
    }
    for (i, &[k0, k1, k2, k3]) in K.as_chunks::<4>().0.iter().enumerate() {
        let j = i % 4;
        if i >= 4 {
            // The message schedule uses W[t-7..t-3] across two vectors.
            let last = words[(j + 3) % 4];
            let mid = _mm_alignr_epi8::<4>(last, words[(j + 2) % 4]);
            let first = _mm_sha256msg1_epu32(words[j], words[(j + 1) % 4]);
            words[j] = _mm_sha256msg2_epu32(_mm_add_epi32(first, mid), last);
        }
        let k = _mm_setr_epi32(k0 as i32, k1 as i32, k2 as i32, k3 as i32);
        let wk = _mm_add_epi32(k, words[j]);
        cdgh = _mm_sha256rnds2_epu32(cdgh, abef, wk);
        abef = _mm_sha256rnds2_epu32(abef, cdgh, _mm_srli_si128::<8>(wk));
    }
    let result = [
        _mm_extract_epi32::<3>(abef),
        _mm_extract_epi32::<2>(abef),
        _mm_extract_epi32::<3>(cdgh),
        _mm_extract_epi32::<2>(cdgh),
        _mm_extract_epi32::<1>(abef),
        _mm_extract_epi32::<0>(abef),
        _mm_extract_epi32::<1>(cdgh),
        _mm_extract_epi32::<0>(cdgh),
    ];
    for (slot, value) in state.iter_mut().zip(result) {
        *slot = slot.wrapping_add(value as u32);
    }
}

fn compress(state: &mut [u32; 8], block: &[u8; 64]) {
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("sha")
        && is_x86_feature_detected!("ssse3")
        && is_x86_feature_detected!("sse4.1")
    {
        // SAFETY: All features required by compress_sha were detected above.
        return unsafe { compress_sha(state, block) };
    }
    compress_scalar(state, block);
}

fn compress_scalar(state: &mut [u32; 8], block: &[u8; 64]) {
    let mut w = [0u32; 64];
    for (i, bytes) in block.as_chunks::<4>().0.iter().enumerate() {
        w[i] = u32::from_be_bytes(*bytes);
    }
    for i in 16..64 {
        let x = w[i - 15];
        let y = w[i - 2];
        let s0 = x.rotate_right(7) ^ x.rotate_right(18) ^ (x >> 3);
        let s1 = y.rotate_right(17) ^ y.rotate_right(19) ^ (y >> 10);
        w[i] = w[i - 16]
            .wrapping_add(s0)
            .wrapping_add(w[i - 7])
            .wrapping_add(s1);
    }
    let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut h] = *state;
    for (k, word) in K.into_iter().zip(w) {
        let sum1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
        let choose = (e & f) ^ (!e & g);
        let t1 = h
            .wrapping_add(sum1)
            .wrapping_add(choose)
            .wrapping_add(k)
            .wrapping_add(word);
        let sum0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
        let majority = (a & b) ^ (a & c) ^ (b & c);
        let t2 = sum0.wrapping_add(majority);
        [a, b, c, d, e, f, g, h] = [t1.wrapping_add(t2), a, b, c, d.wrapping_add(t1), e, f, g];
    }
    for (slot, value) in state.iter_mut().zip([a, b, c, d, e, f, g, h]) {
        *slot = slot.wrapping_add(value);
    }
}

pub(crate) fn digest(mut reader: impl Read) -> io::Result<String> {
    let mut state = INITIAL;
    let mut block = [0; 64];
    let mut used = 0;
    let mut bytes = 0u64;
    loop {
        let n = match reader.read(&mut block[used..]) {
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            result => result?,
        };
        if n == 0 {
            break;
        }
        bytes = bytes
            .checked_add(n as u64)
            .filter(|&n| n <= u64::MAX / 8)
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "SHA-256 message too long")
            })?;
        used += n;
        if used == block.len() {
            compress(&mut state, &block);
            used = 0;
        }
    }
    block[used] = 0x80;
    block[used + 1..].fill(0);
    if used >= 56 {
        compress(&mut state, &block);
        block.fill(0);
    }
    block[56..].copy_from_slice(&(bytes * 8).to_be_bytes());
    compress(&mut state, &block);
    let mut hex = String::with_capacity(64);
    for word in state {
        write!(hex, "{word:08x}").unwrap();
    }
    Ok(hex)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn dispatched_compression_matches_scalar() {
        let mut state = INITIAL;
        let mut scalar = INITIAL;
        for n in 0..128 {
            let data = std::array::from_fn(|i| (i * 113 + n) as u8);
            compress(&mut state, &data);
            compress_scalar(&mut scalar, &data);
            assert_eq!(state, scalar);
        }
    }

    #[test]
    fn known_answers_across_buffer_and_padding_boundaries() {
        for (input, expected) in [
            (
                &b""[..],
                "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
            ),
            (
                b"abc",
                "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad",
            ),
            (
                b"abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq",
                "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1",
            ),
            (
                &[b'a'; 55],
                "9f4390f8d30c2dd92ec9f095b65e2b9ae9b0a925a5258e241c9f1e910f734318",
            ),
            (
                &[b'a'; 56],
                "b35439a4ac6f0948b6d6f9e3c6af0f5f590ce20f1bde7090ef7970686ec6738a",
            ),
            (
                &[b'a'; 64],
                "ffe054fe7ae0cb6dc65c3af9b61d5209f439851db43d0ba5997337df154668eb",
            ),
            (
                &vec![b'a'; 1_000_000],
                "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0",
            ),
        ] {
            for size in [13, 64, 8192] {
                assert_eq!(
                    digest(io::BufReader::with_capacity(size, input)).unwrap(),
                    expected
                );
            }
        }
    }
}
