//! Exact incremental clipping in four dimensions.
//! Compile with overflow checks. Each row stores four coefficients
//! followed by a right-hand side. Vertex numerators share a denominator.
use std::collections::BTreeMap;
use std::slice;
type I = i128;
type Row = [I; 5];
type Basis = [usize; 4];
type M = [[I; 4]; 4];
#[inline(always)]
fn det(a: M) -> I {
    let d = |i: usize, j: usize, k: usize, l: usize| a[i][k] * a[j][l] - a[i][l] * a[j][k];
    d(0, 1, 0, 1) * d(2, 3, 2, 3) - d(0, 1, 0, 2) * d(2, 3, 1, 3)
        + d(0, 1, 0, 3) * d(2, 3, 1, 2)
        + d(0, 1, 1, 2) * d(2, 3, 0, 3)
        - d(0, 1, 1, 3) * d(2, 3, 0, 2)
        + d(0, 1, 2, 3) * d(2, 3, 0, 1)
}
#[derive(Copy, Clone)]
struct Vert {
    act: Basis,
    num: Row,
    adj: Basis,
}
fn vertex(act: Basis, p: &[Row]) -> Vert {
    let mut a = [[0; 4]; 4];
    for i in 0..4 {
        a[i].copy_from_slice(&p[act[i]][..4]);
    }
    let mut num = [0; 5];
    let d = det(a);
    assert_ne!(d, 0);
    num[4] = d.abs();
    for j in 0..4 {
        let mut b = a;
        for i in 0..4 {
            b[i][j] = p[act[i]][4];
        }
        num[j] = det(b) * d.signum();
    }
    Vert {
        act,
        num,
        adj: [usize::MAX; 4],
    }
}
fn outside(v: &Vert, p: &[Row], k: usize) -> bool {
    let x = &v.num;
    let f = p[k];
    let s = f[0] * x[0] + f[1] * x[1] + f[2] * x[2] + f[3] * x[3] - f[4] * x[4];
    if s != 0 {
        return s > 0;
    }
    // b_i is perturbed by eps^(i+1). Earlier indices dominate.
    let mut a = [[0; 4]; 4];
    for i in 0..4 {
        a[i].copy_from_slice(&p[v.act[i]][..4]);
    }
    let sign = det(a).signum();
    for i in 0..4 {
        let mut b = a;
        b[i].copy_from_slice(&f[..4]);
        let d = det(b);
        if d != 0 {
            return d.signum() == sign;
        }
    }
    false
}
// Each edge is indexed by the active label it drops. A new vertex
// retains three old labels and appends the current clipping label.
// Two such vertices share a new edge when two old labels coincide.
fn clip(p: &[Row]) -> Vec<Vert> {
    let mut v = Vec::new();
    for i in 0..16 {
        let mut x = vertex(std::array::from_fn(|j| 2 * j + ((i >> j) & 1)), p);
        x.adj = std::array::from_fn(|j| i ^ (1 << j));
        v.push(x);
    }
    const MISS: usize = usize::MAX;
    let mut idx = Vec::new();
    let mut new = Vec::new();
    let mut edges = BTreeMap::new();
    for k in 8..p.len() {
        idx.clear();
        let mut n: usize = 0;
        for x in &v {
            if outside(x, p, k) {
                idx.push(MISS)
            } else {
                idx.push(n);
                n += 1
            }
        }
        if n == v.len() {
            continue;
        }
        new.clear();
        for (i, &x) in v.iter().enumerate() {
            if idx[i] != MISS {
                new.push(x);
            }
        }
        for (i, &x) in v.iter().enumerate() {
            let a = idx[i];
            if a == MISS {
                continue;
            }
            for j in 0..4 {
                let b = idx[x.adj[j]];
                if b != MISS {
                    new[a].adj[j] = b;
                    continue;
                }
                let c = new.len();
                new[a].adj[j] = c;
                let mut labels = x.act;
                for l in j..3 {
                    labels[l] = labels[l + 1];
                }
                labels[3] = k;
                let mut w = vertex(labels, p);
                w.adj[3] = a;
                for l in 0..3 {
                    let key = (
                        labels[if l == 0 { 1 } else { 0 }],
                        labels[if l == 2 { 1 } else { 2 }],
                    );
                    if let Some((u, m)) = edges.remove(&key) {
                        let z: &mut Vert = &mut new[u];
                        z.adj[m] = c;
                        w.adj[l] = u;
                    } else {
                        edges.insert(key, (c, l));
                    }
                }
                new.push(w);
            }
        }
        assert!(edges.is_empty());
        std::mem::swap(&mut new, &mut v);
    }
    v
}
// Extract 26 fractional bits without multiplying the numerator by 2^26.
fn floor_scaled(num: I, den: I) -> i64 {
    assert!(num.abs() <= den && den > 0);
    let mut a = num.div_euclid(den);
    let mut b = num.rem_euclid(den);
    for _ in 0..26 {
        a *= 2;
        b *= 2;
        if b >= den {
            a += 1;
            b -= den;
        }
    }
    a as i64
}
pub const SIDE: i64 = 1 << 26;
#[no_mangle]
pub unsafe extern "C" fn vertices(
    n: usize,
    input: *const i64,
    capacity: usize,
    output: *mut i64,
) -> i32 {
    let rows = slice::from_raw_parts(input, n * 5);
    let mut p = Vec::new();
    for i in 0..8 {
        let mut r = [0; 5];
        r[i / 2] = if i % 2 == 0 { -1 } else { 1 };
        r[4] = 1;
        p.push(r);
    }
    for r in rows.chunks(5) {
        assert!(r.iter().all(|&x| x.unsigned_abs() <= 1 << 23));
        p.push(std::array::from_fn(|j| r[j] as I));
    }
    let vv = clip(&p);
    if vv.len() > capacity {
        return -1;
    }
    let dst = slice::from_raw_parts_mut(output, capacity * 4);
    for (z, o) in vv.iter().zip(dst.chunks_mut(4)) {
        for j in 0..4 {
            o[j] = floor_scaled(z.num[j], z.num[4]);
        }
    }
    vv.len() as i32
}
// Four times the lift from successive gaps to centered coordinates.
fn lift(x: &[i64]) -> [i64; 5] {
    let a = x[0];
    let b = x[1];
    let c = x[2];
    let t = x[3];
    [
        3 * a + 2 * b + c,
        -a + 2 * b + c,
        -a - 2 * b + c,
        -a - 2 * b - 3 * c,
        4 * t,
    ]
}
#[no_mangle]
pub unsafe extern "C" fn maxpair(
    n: usize,
    first: *const i64,
    m: usize,
    second: *const i64,
    pm: *const i64,
    out: *mut i64,
) -> i64 {
    let a = slice::from_raw_parts(first, n * 4);
    let b = slice::from_raw_parts(second, m * 4);
    let p = slice::from_raw_parts(pm, 5);
    let loc = slice::from_raw_parts_mut(out, 2);
    let mut w: Vec<[i64; 5]> = Vec::with_capacity(m);
    for x in b.chunks(4) {
        let v = lift(x);
        w.push(std::array::from_fn(|j| v[p[j] as usize]));
    }
    let mut ret = -1;
    for (i, x) in a.chunks(4).enumerate() {
        let u = lift(x);
        for (j, v) in w.iter().enumerate() {
            let mut d = 0;
            for k in 0..5 {
                // Each endpoint incurs at most six units in any lifted coordinate.
                let e = (u[k] - v[k]).abs() + 12;
                d += e * e;
            }
            if d > ret {
                ret = d;
                loc[0] = i as i64;
                loc[1] = j as i64;
            }
        }
    }
    ret
}
