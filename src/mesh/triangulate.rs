//! Ear-clipping triangulation of simple 2D polygons.

/// Signed area (positive for counter-clockwise).
pub fn signed_area(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    (0..n).map(|i| {
        let a = p[i];
        let b = p[(i + 1) % n];
        a[0] * b[1] - b[0] * a[1]
    })
    .sum::<f64>()
        * 0.5
}

fn cross(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

fn in_triangle(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let eps = -1e-12;
    cross(a, b, p) >= eps && cross(b, c, p) >= eps && cross(c, a, p) >= eps
}

/// Triangulate a simple polygon. Returns index triples, all
/// counter-clockwise (regardless of the input orientation).
pub fn triangulate(poly: &[[f64; 2]]) -> Vec<[usize; 3]> {
    let n = poly.len();
    if n < 3 {
        return vec![];
    }
    let mut idx: Vec<usize> = (0..n).collect();
    if signed_area(poly) < 0.0 {
        idx.reverse();
    }
    let scale = poly.iter().fold(0.0f64, |m, p| m.max(p[0].abs()).max(p[1].abs())).max(1e-300);
    let tol = 1e-14 * scale * scale;
    let mut out = Vec::with_capacity(n - 2);
    let mut guard = 0;
    while idx.len() > 3 {
        let m = idx.len();
        let mut found = false;
        for i in 0..m {
            let (ia, ib, ic) = (idx[(i + m - 1) % m], idx[i], idx[(i + 1) % m]);
            let (a, b, c) = (poly[ia], poly[ib], poly[ic]);
            let cr = cross(a, b, c);
            if cr <= tol {
                // reflex or collinear; drop exactly collinear/duplicate vertices
                if cr.abs() <= tol && ((b[0] - a[0]) * (c[0] - b[0]) + (b[1] - a[1]) * (c[1] - b[1]) >= 0.0) {
                    idx.remove(i);
                    found = true;
                    break;
                }
                continue;
            }
            let ear = idx.iter().all(|&k| {
                k == ia || k == ib || k == ic || {
                    let p = poly[k];
                    // coincident vertices do not block an ear
                    let same = |q: [f64; 2]| (p[0] - q[0]).abs() < 1e-12 && (p[1] - q[1]).abs() < 1e-12;
                    same(a) || same(b) || same(c) || !in_triangle(p, a, b, c)
                }
            });
            if ear {
                out.push([ia, ib, ic]);
                idx.remove(i);
                found = true;
                break;
            }
        }
        if !found {
            // degenerate / self-intersecting input: fall back to a fan
            guard += 1;
            if guard > 1 {
                for k in 1..idx.len() - 1 {
                    out.push([idx[0], idx[k], idx[k + 1]]);
                }
                return out;
            }
            // remove the vertex with the smallest |cross| and retry
            let m = idx.len();
            let (mut best, mut bv) = (0, f64::INFINITY);
            for i in 0..m {
                let c = cross(poly[idx[(i + m - 1) % m]], poly[idx[i]], poly[idx[(i + 1) % m]]).abs();
                if c < bv {
                    bv = c;
                    best = i;
                }
            }
            idx.remove(best);
        }
    }
    if idx.len() == 3 && cross(poly[idx[0]], poly[idx[1]], poly[idx[2]]) > tol {
        out.push([idx[0], idx[1], idx[2]]);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn l_shape() {
        let p = [[0.0, 0.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0], [1.0, 2.0], [0.0, 2.0]];
        let t = triangulate(&p);
        assert_eq!(t.len(), 4);
        let area: f64 = t.iter().map(|t| signed_area(&[p[t[0]], p[t[1]], p[t[2]]])).sum();
        assert!((area - 3.0).abs() < 1e-12);
    }
}
