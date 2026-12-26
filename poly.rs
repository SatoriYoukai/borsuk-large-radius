//! Exact halfspace intersections and distances. Compile with overflow checks.
use std::io::{self, Read};

type Z = i128;
type Row = [Z; 5]; // a . y <= b
const G: Z = 1 << 20;
const SCALE: Z = 4*G*G;
const D: i64 = 1 << 28;

fn shrink(r: Row) -> Row {
    // Round out on |y_i| <= 1 after a positive rescaling.
    let den = r.iter().map(|x| x.abs()).max().unwrap();
    let p = (1 << 24) - 8;
    let mut a = [0;5];
    let mut rhs = r[4]*p;
    for i in 0..4 {
        a[i] = (p*r[i]).div_euclid(den);
        rhs += p*r[i]-a[i]*den;
    }
    a[4] = -(-rhs).div_euclid(den);
    assert!(a.iter().all(|x| x.abs() <= 1 << 24));
    a
}

fn minor(a: Row, b: Row, c: Row, d: Row, skip: usize) -> Z {
    let mut cols = [0;4];
    for i in 0..4 {cols[i] = i + usize::from(i>=skip);}
    let [s, t, u, v] = cols;
    let det3 = |i: usize, j: usize, k: usize| {
        b[i]*(c[j]*d[k]-c[k]*d[j]) - b[j]*(c[i]*d[k]-c[k]*d[i])
            + b[k]*(c[i]*d[j]-c[j]*d[i])
    };
    a[s]*det3(t, u, v) - a[t]*det3(s, u, v) + a[u]*det3(s, t, v) - a[v]*det3(s, t, u)
}

#[derive(Clone)]
struct Vertex {
    x: Row, // homogeneous gap coordinates (positive denominator)
    on: Vec<usize>, // all tight halfspaces, in increasing order
    image: [i64;5], // sorted coordinates and height on the D-grid
}

impl Vertex {
    fn new(x: Row, on: Vec<usize>) -> Self {
        let [a, b, c, t, z] = x;
        assert!(z>0 && a>=0 && b>=0 && c>=0 && a<=z && b<=z && c<=z && t.abs()<=z);
        // Divide in two 14-bit stages to keep the numerators in range.
        let floor = |v: Z| {
            let den = 4*z;
            let (q, r) = ((v*(1<<14)).div_euclid(den), (v*(1<<14)).rem_euclid(den));
            i64::try_from((q*(1<<14)) + ((r*(1<<14))/den)).unwrap()
        };
        let image = [3*a+2*b+c, -a+2*b+c, -a-2*b+c, -a-2*b-3*c, 4*t].map(floor);
        Vertex{x, on, image}
    }
    fn side(&self, a: Row) -> Z {
        let mut v = -a[4]*self.x[4];
        for i in 0..4 {v+=a[i]*self.x[i];}
        v
    }
    fn point(&self) -> [Z;4] {
        std::array::from_fn(|i| (self.x[i]*G).div_euclid(self.x[4]))
    }
}

struct Bag {planes: Vec<Row>, vertices: Vec<Vertex>}
impl Bag {
    fn new() -> Self {
        let mut planes = Vec::new();
        for j in 0..4 {
            let mut bottom = [0;5];
            bottom[j] = -1;
            bottom[4] = Z::from(j==3);
            let mut top = [0;5];
            top[j] = 1;
            top[4] = 1;
            planes.extend([bottom, top]);
        }
        let mut vertices = Vec::new();
        for i in 0..16 {
            let on: Vec<usize>=(0..4).map(|j| 2*j+((i>>j)&1)).collect();
            let mut x = [1;5];
            for j in 0..4 {x[j] = planes[on[j]][4]*planes[on[j]][j];}
            vertices.push(Vertex::new(x, on));
        }
        Bag{planes, vertices}
    }

    fn cut(&mut self, plane: Row) -> bool {
        let k = self.planes.len();
        let signs: Vec<Z>=self.vertices.iter().map(|v| v.side(plane)).collect();
        // A redundant inequality is discarded, even if it touches.
        if !signs.iter().any(|&s|s>0){return false;}
        let mut neg = Vec::new();
        let mut pos = Vec::new();
        let mut next = Vec::new();
        for (mut vertex, side) in self.vertices.drain(..).zip(signs) {
            if side==0 {vertex.on.push(k); next.push(vertex);}
            else if side<0 {neg.push(vertex);}
            else {pos.push(vertex);}
        }
        // An edge crosses the cut iff its endpoints straddle the plane
        // and three common tight normals together with the new one have rank 4.
        let mut common = Vec::new();
        for lo in &neg {
            'pair: for hi in &pos {
                common.clear();
                let mut j = 0;
                for &e in &lo.on {
                    while j<hi.on.len() && hi.on[j]<e {j+=1;}
                    if j<hi.on.len() && hi.on[j]==e {common.push(e);}
                }
                for l in 2..common.len() {
                    for m in 1..l {
                        for n in 0..m {
                            let [a, b, c] = [n, m, l].map(|i|self.planes[common[i]]);
                            let det = minor(a, b, c, plane, 4);
                            if det==0 {continue;}
                            let mut x = [0;5];
                            x[4] = det.abs();
                            for i in 0..4 {
                                x[i] = minor(a, b, c, plane, i)*det.signum()*[ -1, 1, -1, 1 ][i];
                            }
                            common.push(k);
                            next.push(Vertex::new(x, common.clone()));
                            continue 'pair;
                        }
                    }
                }
            }
        }
        next.extend(neg);
        self.vertices = next;
        self.planes.push(plane);
        true
    }

    fn improve(&mut self, v: &Vertex, balls: &[Row]) -> bool {
        let [a, b, c, t] = v.point();
        // g = 2 G grad q(p) and q below is SCALE times q(p).
        let g = [3*a+2*b+c, 2*a+4*b+2*c, a+2*b+3*c, 4*t];
        let q = g[0]*a+g[1]*b+g[2]*c+g[3]*t;
        let mut progress = false;
        for &ball in balls {
            let mut r = ball;
            for i in 0..4 {r[i]+=2*G*g[i];}
            r[4]+=q;
            let f = shrink(r); if v.side(f)>0 {progress |= self.cut(f);}
        }
        progress
    }
}

fn compare(bags: &mut [Bag], balls: &[Row], i: usize, j: usize, perm: [usize;5]) -> i64 {
    for _ in 0..500 {
        let mut top = 0;
        let mut hit = (0, 0);
        for (s, u) in bags[i].vertices.iter().enumerate() {
            for (t, v) in bags[j].vertices.iter().enumerate() {
                let mut dist = 0;
                for l in 0..5 {
                    let w = (u.image[l]-v.image[perm[l]]).abs()+1;
                    dist+=w*w;
                }
                if dist>top {top = dist;hit = (s, t);}
            }
        }
        // Empty bags give zero. All later cuts only shrink these regions.
        if top<D*D {return top;}
        let x = bags[i].vertices[hit.0].clone();
        let y = bags[j].vertices[hit.1].clone();
        if !(bags[i].improve(&x, balls) | bags[j].improve(&y, balls)) {
            panic!("failed comparison {} {} {}, {:?} {:?}", i, j, top, x.point(), y.point());
        }
    }
    panic!("cut limit")
}

fn main() {
    let mut text = String::new();
    io::stdin().read_to_string(&mut text).unwrap();
    let mut nums = text.split_whitespace().map(|s|s.parse::<Z>().unwrap());
    let mut take = ||nums.next().unwrap();
    assert_eq!(take(), SCALE);
    let count = take();
    for task in 0..count {
        let n = take();
        let balls: Vec<Row>=(0..n).map(|_|std::array::from_fn(|_|take())).collect();
        let mut bags = Vec::new();
        for _ in 0..take() {
            let mut bag = Bag::new();
            for _ in 0..take() {bag.cut(shrink(std::array::from_fn(|_|take())));}
            bags.push(bag);
        }
        let mut peak = 0;
        let count = take();
        assert!(count>0);
        for _ in 0..count {
            let i = usize::try_from(take()).unwrap();
            let j = usize::try_from(take()).unwrap();
            let perm = std::array::from_fn(|_|usize::try_from(take()).unwrap());
            peak = peak.max(compare(&mut bags, &balls, i, j, perm));
        }
        println!("{} {} {}", task, count, peak);
    }
    assert!(nums.next().is_none());
}


