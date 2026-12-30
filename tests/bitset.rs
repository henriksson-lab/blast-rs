//! Bit vectors written by `bm::serializer` (tools/bitset/gen.cpp), as intervals and in serialized form.
use ncbi_toolkit::util::bitset::bm::bvector;
use ncbi_toolkit::util::bitset::bmserial::deserialize;

#[test]
fn deserialized_vectors() {
    let file = std::env::var("BITSET_FILE").unwrap_or("tests/data/bitset.bin".into());
    let data = std::fs::read(file).unwrap();
    let mut rest = &data[..];
    let mut get = |n: usize| {
        let (a, b) = rest.split_at(n);
        rest = b;
        a
    };
    let number = |x: &[u8]| u32::from_le_bytes(x.try_into().unwrap());
    let mut offset = 0;
    let (mut cases, mut bad) = (0, vec![]);
    while offset < data.len() {
        let size = number(get(4));
        let n = number(get(4)) as usize;
        let expected: Vec<(u32, u32)> = get(n * 8).chunks(8).map(|x| (number(&x[..4]), number(&x[4..]))).collect();
        let len = number(get(4)) as usize;
        let blob = get(len);
        offset += 12 + n * 8 + len;
        let mut bv = bvector::with_size(size);
        match deserialize(&mut bv, blob) {
            Ok(()) if bv.ranges().eq(expected.iter().copied()) => {}
            Ok(()) => bad.push((cases, "other bits")),
            Err(_) => bad.push((cases, "error")),
        }
        // data that ends early is an error or gives some bits, but doesn't crash
        for part in [len / 3, len.saturating_sub(1)] {
            let _ = deserialize(&mut bvector::with_size(size), &blob[..part]);
        }
        cases += 1;
    }
    assert!(cases > 0);
    assert!(bad.is_empty(), "{} of {cases}: {:?}", bad.len(), &bad[..bad.len().min(20)]);
}
