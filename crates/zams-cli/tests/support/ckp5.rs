//! Compare the portable part of a CKP5 recording across producers.
use zams_cli::pdk_install::{hex, sha256_bytes};

/// Validate the whole image and the producing backend before separating
/// the peer identity. Solver and host state, wire, recordings, accounting,
/// optional binary meter state and the observation digest all compare exactly.
pub fn common<'a>(image: &'a [u8], backend: &str) -> (Vec<u8>, &'a str) {
    let (payload, checksum) = image.split_at(image.len() - 64);
    assert_eq!(hex(&sha256_bytes(payload)).as_bytes(), checksum);
    let body = payload.strip_prefix(b"ZAMSCOSIMCKP5").unwrap();
    let mut pos = 64;
    let size = |i| u64::from_le_bytes(body[i..i + 8].try_into().unwrap()) as usize;
    for _ in 0..5 {
        pos += 8 + size(pos);
    }
    let end = pos + 8 + size(pos);
    assert_eq!(body.len() - end, 64);
    let mut common = body[..pos].to_vec();
    // Separate the peer and ordered project digests from common state. The length of this section
    // includes the backend name, so check its framing above.
    let mut fields = body[pos + 8..end].splitn(9, |&b| b == b'\n');
    for _ in 0..5 {
        common.extend(fields.next().unwrap());
        common.push(b'\n');
    }
    let digest = fields
        .next()
        .unwrap()
        .strip_prefix(b"peer_sha256=")
        .unwrap();
    assert_eq!(digest.len(), 64);
    assert!(digest.iter().all(u8::is_ascii_hexdigit));
    assert_eq!(
        fields.next().unwrap().strip_prefix(b"backend=").unwrap(),
        backend.as_bytes()
    );
    let project = fields
        .next()
        .unwrap()
        .strip_prefix(b"project_sha256=")
        .unwrap();
    assert_eq!(project.len(), 64);
    assert!(project.iter().all(u8::is_ascii_hexdigit));
    common.extend(fields.next().unwrap());
    common.extend(&body[end..]);
    (common, std::str::from_utf8(digest).unwrap())
}
