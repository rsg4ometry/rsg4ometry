//! Face tessellation in the parameter domain of the surface.

use super::geom::Surface;
use crate::math::Vec3;
use std::collections::HashMap;

/// Tessellation options.
#[derive(Clone, Copy, Debug)]
pub struct TessOptions {
    /// Maximum distance (mm) between a triangle edge midpoint and the
    /// surface.
    pub chord_tolerance: f64,
    /// Maximum angle (radians) subtended by one segment of a curved edge.
    pub max_angle: f64,
}

impl Default for TessOptions {
    fn default() -> Self {
        TessOptions { chord_tolerance: 0.05, max_angle: std::f64::consts::PI / 16.0 }
    }
}

/// A vertex of the parameter-domain polygon: scaled (u, v) and the exact
/// 3D point for boundary vertices.
#[derive(Clone, Copy, Debug)]
struct V {
    uv: [f64; 2],
    p: Option<Vec3>,
}

fn cross(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

pub fn signed_area(p: &[[f64; 2]]) -> f64 {
    let n = p.len();
    (0..n).map(|i| p[i][0] * p[(i + 1) % n][1] - p[(i + 1) % n][0] * p[i][1]).sum::<f64>() * 0.5
}

fn point_in_polygon(p: [f64; 2], poly: &[[f64; 2]]) -> bool {
    let mut inside = false;
    let n = poly.len();
    let mut j = n - 1;
    for i in 0..n {
        let (a, b) = (poly[i], poly[j]);
        if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0] {
            inside = !inside;
        }
        j = i;
    }
    inside
}

fn in_triangle(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let e = 1e-14;
    cross(a, b, p) > e && cross(b, c, p) > e && cross(c, a, p) > e
}

/// Inside or on the boundary (relative tolerance).
fn in_closed_triangle(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let l = dist2(a, b).max(dist2(b, c)).max(dist2(c, a)).sqrt();
    let e = -1e-12 * l;
    let t = |u: [f64; 2], v: [f64; 2]| cross(u, v, p) / dist2(u, v).sqrt().max(1e-300);
    t(a, b) >= e && t(b, c) >= e && t(c, a) >= e
}

/// Merge holes (clockwise) into the counter-clockwise outer polygon with
/// bridge edges; returns indices into `pts`.
fn bridge_holes(pts: &[[f64; 2]], outer: Vec<usize>, mut holes: Vec<Vec<usize>>) -> Vec<usize> {
    let mut poly = outer;
    // rightmost holes first
    holes.sort_by(|a, b| {
        let ma = a.iter().map(|i| pts[*i][0]).fold(f64::MIN, f64::max);
        let mb = b.iter().map(|i| pts[*i][0]).fold(f64::MIN, f64::max);
        mb.total_cmp(&ma)
    });
    for h in holes {
        // hole vertex with max x
        let (hk, &hm) = h.iter().enumerate().max_by(|a, b| pts[*a.1][0].total_cmp(&pts[*b.1][0])).unwrap();
        let m = pts[hm];
        // closest visible polygon vertex: nearest intersection of the +x ray
        let n = poly.len();
        let mut best: Option<(f64, usize)> = None;
        for i in 0..n {
            let (a, b) = (pts[poly[i]], pts[poly[(i + 1) % n]]);
            if (a[1] <= m[1] && b[1] >= m[1]) || (b[1] <= m[1] && a[1] >= m[1]) {
                if (b[1] - a[1]).abs() < 1e-300 {
                    continue;
                }
                let x = a[0] + (m[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
                if x >= m[0] - 1e-12 && best.is_none_or(|bb| x < bb.0) {
                    // candidate: endpoint with larger x
                    let k = if a[0] > b[0] { i } else { (i + 1) % n };
                    best = Some((x, k));
                }
            }
        }
        let mut k = match best {
            Some((_, k)) => k,
            None => (0..n).min_by(|a, b| dist2(pts[poly[*a]], m).total_cmp(&dist2(pts[poly[*b]], m))).unwrap(),
        };
        // a reflex vertex inside the triangle (m, hit, candidate) blocks the
        // view: use the closest such vertex instead
        if let Some((x, _)) = best {
            let p = pts[poly[k]];
            let hit = [x, m[1]];
            let mut bestd = f64::MAX;
            for i in 0..n {
                let q = pts[poly[i]];
                if i != k && (in_triangle(q, m, hit, p) || in_triangle(q, m, p, hit)) {
                    let d = dist2(q, m);
                    if d < bestd {
                        bestd = d;
                        k = i;
                    }
                }
            }
        }
        let mut np = Vec::with_capacity(poly.len() + h.len() + 2);
        np.extend_from_slice(&poly[..=k]);
        for j in 0..=h.len() {
            np.push(h[(hk + j) % h.len()]);
        }
        np.push(poly[k]);
        np.extend_from_slice(&poly[k + 1..]);
        poly = np;
    }
    poly
}

/// Counter-clockwise and not (nearly) degenerate.
fn proper(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let l = dist2(a, b).max(dist2(b, c)).max(dist2(c, a));
    cross(a, b, c) > 1e-9 * l
}

fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)
}

/// Ear clipping of a (weakly) simple counter-clockwise polygon.
fn ear_clip(pts: &[[f64; 2]], poly: &[usize]) -> Vec<[usize; 3]> {
    let mut idx: Vec<usize> = poly.to_vec();
    let mut out = Vec::new();
    let mut guard = 0;
    while idx.len() > 3 && guard < 100000 {
        guard += 1;
        let n = idx.len();
        let mut found = None;
        let mut best_fallback = (f64::MIN, 0);
        for i in 0..n {
            let (a, b, c) = (idx[(i + n - 1) % n], idx[i], idx[(i + 1) % n]);
            let (pa, pb, pc) = (pts[a], pts[b], pts[c]);
            let cr = cross(pa, pb, pc);
            let sin = cr / (dist2(pa, pb) * dist2(pb, pc)).sqrt().max(1e-300);
            if sin > best_fallback.0 {
                best_fallback = (sin, i);
            }
            if sin <= 1e-9 {
                continue;
            }
            let blocked = idx.iter().any(|&j| {
                j != a && j != b && j != c && {
                    let q = pts[j];
                    q != pa && q != pb && q != pc && in_closed_triangle(q, pa, pb, pc)
                }
            });
            if !blocked {
                found = Some(i);
                break;
            }
        }
        let i = found.unwrap_or_else(|| {
            // no proper ear: drop a (near) collinear vertex if there is one
            (0..n)
                .find(|&i| {
                    let (a, b, c) = (pts[idx[(i + n - 1) % n]], pts[idx[i]], pts[idx[(i + 1) % n]]);
                    cross(a, b, c).abs() <= 1e-9 * (dist2(a, b) * dist2(b, c)).sqrt()
                })
                .unwrap_or(best_fallback.1)
        });
        let n = idx.len();
        let (a, b, c) = (idx[(i + n - 1) % n], idx[i], idx[(i + 1) % n]);
        let cr = cross(pts[a], pts[b], pts[c]);
        if cr > 1e-9 * (dist2(pts[a], pts[b]) * dist2(pts[b], pts[c])).sqrt() {
            out.push([a, b, c]);
        }
        idx.remove(i);
    }
    if idx.len() == 3 && cross(pts[idx[0]], pts[idx[1]], pts[idx[2]]) > 0.0 {
        out.push([idx[0], idx[1], idx[2]]);
    }
    out
}

/// Triangulate polygons with holes (all in the same vertex array).
pub fn triangulate_regions(pts: &[[f64; 2]], outers: &[Vec<usize>], holes: &[Vec<usize>]) -> Vec<[usize; 3]> {
    let mut assigned: Vec<Vec<Vec<usize>>> = vec![Vec::new(); outers.len()];
    for h in holes {
        let p = pts[h[0]];
        let o = outers.iter().position(|o| point_in_polygon(p, &o.iter().map(|i| pts[*i]).collect::<Vec<_>>()));
        if let Some(o) = o {
            assigned[o].push(h.clone());
        }
    }
    let mut tris = Vec::new();
    for (o, hs) in outers.iter().zip(assigned) {
        let poly = bridge_holes(pts, o.clone(), hs);
        tris.extend(ear_clip(pts, &poly));
    }
    tris
}

/// A boundary loop as passed to [`tessellate`]: 3D points in order, with
/// the interior of the face on the left in the surface's (u, v) frame.
pub struct Loop {
    pub points: Vec<Vec3>,
}

/// Scaled parameter frame: `rot` swaps the roles of u and v (rotation
/// by -90 degrees, which preserves orientation) so that the wrapping
/// direction is always the first coordinate.
#[derive(Clone, Copy)]
struct Param2 {
    mu: f64,
    mv: f64,
    rot: bool,
}

impl Param2 {
    fn to_xy(self, u: f64, v: f64) -> [f64; 2] {
        let (a, b) = (u * self.mu, v * self.mv);
        if self.rot { [b, -a] } else { [a, b] }
    }
    fn to_uv(self, p: [f64; 2]) -> (f64, f64) {
        if self.rot { (-p[1] / self.mu, p[0] / self.mv) } else { (p[0] / self.mu, p[1] / self.mv) }
    }
}

/// Triangles (3D, counter-clockwise about Su x Sv) of the part of
/// `surf` bounded by `loops`. An empty `loops` means the whole (closed)
/// surface.
pub fn tessellate(surf: &Surface, loops: &[Loop], opts: &TessOptions) -> Vec<[Vec3; 3]> {
    let (pu, pv) = surf.periods();
    let (mu, mv) = surf.metric();
    if loops.iter().all(|l| l.points.len() < 3) {
        return full_domain(surf, opts);
    }

    // map the loops to unwrapped (u, v)
    struct L {
        uv: Vec<(f64, f64, Vec3)>,
        du: f64,
        dv: f64,
    }
    let mut ls: Vec<L> = Vec::new();
    for l in loops.iter().filter(|l| l.points.len() >= 2) {
        let mut uv: Vec<(f64, f64, bool)> = Vec::with_capacity(l.points.len());
        for p in &l.points {
            let hint = uv.last().map(|x: &(f64, f64, bool)| (x.0, x.1));
            let (u, v) = surf.inverse_hint(*p, hint);
            uv.push((u, v, surf.is_pole(v)));
        }
        // start at a regular vertex
        let n = uv.len();
        let Some(start) = (0..n).find(|i| !uv[*i].2) else { continue };
        let pts3: Vec<Vec3> = (0..n).map(|k| l.points[(start + k) % n]).collect();
        let mut raw: Vec<(f64, f64, bool)> = (0..n).map(|k| uv[(start + k) % n]).collect();
        // continuous unwrapping from the new start
        for i in 1..n {
            if raw[i].2 {
                continue;
            }
            let prev = (0..i).rev().find(|k| !raw[*k].2).unwrap();
            if let Some(per) = pu {
                raw[i].0 += ((raw[prev].0 - raw[i].0) / per).round() * per;
            }
            if let Some(per) = pv {
                raw[i].1 += ((raw[prev].1 - raw[i].1) / per).round() * per;
            }
        }
        // poles: u is undefined there; walk along the pole from the
        // incoming to the outgoing u, in the direction that keeps the face
        // on the left (+u at a lower pole, -u at an upper one)
        let mut out: Vec<(f64, f64, Vec3)> = Vec::new();
        let mut shift = 0.0;
        for i in 0..n {
            let (u, v, pole) = raw[i];
            if !pole {
                out.push((u + shift, v, pts3[i]));
                continue;
            }
            let Some(&(ua, va, _)) = out.last() else { continue };
            let next = (1..n).map(|k| (i + k) % n).find(|k| !raw[*k].2).unwrap();
            let closing = next <= i;
            let ub_raw = if closing { out[0].0 } else { raw[next].0 + shift };
            let mut ub = ub_raw;
            if let Some(per) = pu {
                let lower = va > v;
                if lower {
                    while ub - ua <= 1e-9 * per {
                        ub += per;
                    }
                    while ub - ua > per * (1.0 + 1e-9) {
                        ub -= per;
                    }
                } else {
                    while ua - ub <= 1e-9 * per {
                        ub -= per;
                    }
                    while ua - ub > per * (1.0 + 1e-9) {
                        ub += per;
                    }
                }
                if !closing {
                    shift += ub - ub_raw;
                }
            }
            out.push((ua, v, pts3[i]));
            if (ub - ua).abs() > 1e-12 {
                out.push((ub, v, pts3[i]));
            }
        }
        // total change of u and v around the loop
        let m = out.len();
        let (mut du, mut dv) = (0.0, 0.0);
        for i in 0..m {
            let (a, b) = (out[i], out[(i + 1) % m]);
            let (mut x, mut y) = (b.0 - a.0, b.1 - a.1);
            if i + 1 == m {
                if let Some(per) = pu {
                    x -= (x / per).round() * per;
                }
                if let Some(per) = pv {
                    y -= (y / per).round() * per;
                }
            }
            du += x;
            dv += y;
        }
        ls.push(L { du, dv, uv: out });
    }
    let wraps = |d: f64, per: Option<f64>| per.is_some_and(|p| (d.abs() - p).abs() < 0.5 * p);
    let any_u = ls.iter().any(|l| wraps(l.du, pu) && !wraps(l.dv, pv));
    let any_v = ls.iter().any(|l| wraps(l.dv, pv) && !wraps(l.du, pu));
    if ls.iter().any(|l| wraps(l.du, pu) && wraps(l.dv, pv)) || (any_u && any_v) {
        return full_domain(surf, opts);
    }
    let rot = any_v;
    let pm = Param2 { mu, mv, rot };
    let per = if rot { pv.map(|p| p * mv) } else { pu.map(|p| p * mu) };

    let mut verts: Vec<V> = Vec::new();
    let mut outers: Vec<Vec<usize>> = Vec::new();
    let mut holes: Vec<Vec<usize>> = Vec::new();
    let mut wrap_loops: Vec<(Vec<usize>, f64, f64)> = Vec::new();
    for l in &ls {
        let base = verts.len();
        for (u, v, p) in &l.uv {
            verts.push(V { uv: pm.to_xy(*u, *v), p: Some(*p) });
        }
        let idx: Vec<usize> = (base..verts.len()).collect();
        let d = if rot { -l.dv * mv } else { l.du * mu };
        if per.is_some_and(|p| (d.abs() - p).abs() < 0.5 * p) {
            let mean = idx.iter().map(|i| verts[*i].uv[1]).sum::<f64>() / idx.len() as f64;
            wrap_loops.push((idx, d.signum(), mean));
        } else {
            let area = signed_area(&idx.iter().map(|i| verts[*i].uv).collect::<Vec<_>>());
            if area > 0.0 {
                outers.push(idx);
            } else {
                holes.push(idx);
            }
        }
    }

    if !wrap_loops.is_empty() {
        let per = per.unwrap();
        wrap_loops.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (blo, bhi) = match pole_limits(surf, rot) {
            Some(x) => x,
            None => return full_domain(surf, opts),
        };
        let mut used = vec![false; wrap_loops.len()];
        for i in 0..wrap_loops.len() {
            if used[i] {
                continue;
            }
            used[i] = true;
            let (a, dir, _) = wrap_loops[i].clone();
            let mut poly: Vec<usize> = a.clone();
            let a0 = verts[a[0]];
            if dir > 0.0 {
                // closing copy of the first vertex one period later
                let mut c = a0;
                c.uv[0] += per;
                verts.push(c);
                poly.push(verts.len() - 1);
                let partner = (i + 1..wrap_loops.len()).find(|k| !used[*k] && wrap_loops[*k].1 < 0.0);
                match partner {
                    Some(k) => {
                        used[k] = true;
                        let b = wrap_loops[k].0.clone();
                        let n = b.len();
                        // start of B: vertex whose u (shifted into
                        // (a0, a0 + per]) is the largest
                        let mut best = (f64::MIN, 0, 0.0);
                        for (j, vi) in b.iter().enumerate() {
                            let u = verts[*vi].uv[0];
                            let s = ((a0.uv[0] + per - u) / per).floor() * per;
                            if u + s > best.0 {
                                best = (u + s, j, s);
                            }
                        }
                        let (_, k0, s) = best;
                        for j in 0..=n {
                            let idx = (k0 + j) % n;
                            // B is continuous from index 0 to n-1; wrapping
                            // past the end continues one period lower
                            let extra = if k0 + j >= n { -per } else { 0.0 };
                            let mut vv = verts[b[idx]];
                            vv.uv[0] += s + extra;
                            verts.push(vv);
                            poly.push(verts.len() - 1);
                        }
                    }
                    None => {
                        let top = bhi;
                        let p1 = pos_xy(surf, &pm, [a0.uv[0] + per, top]);
                        verts.push(V { uv: [a0.uv[0] + per, top], p: Some(p1) });
                        poly.push(verts.len() - 1);
                        let p2 = pos_xy(surf, &pm, [a0.uv[0], top]);
                        verts.push(V { uv: [a0.uv[0], top], p: Some(p2) });
                        poly.push(verts.len() - 1);
                    }
                }
            } else {
                // a -u loop with nothing below: close along the bottom
                let mut c = a0;
                c.uv[0] -= per;
                verts.push(c);
                poly.push(verts.len() - 1);
                let p1 = pos_xy(surf, &pm, [a0.uv[0] - per, blo]);
                verts.push(V { uv: [a0.uv[0] - per, blo], p: Some(p1) });
                poly.push(verts.len() - 1);
                let p2 = pos_xy(surf, &pm, [a0.uv[0], blo]);
                verts.push(V { uv: [a0.uv[0], blo], p: Some(p2) });
                poly.push(verts.len() - 1);
            }
            outers.push(poly);
        }
        // holes may need shifting by whole periods to fall inside a strip
        for h in holes.iter_mut() {
            let p = verts[h[0]].uv;
            for k in [0.0, per, -per, 2.0 * per, -2.0 * per] {
                let inside = outers.iter().any(|o| point_in_polygon([p[0] + k, p[1]], &o.iter().map(|i| verts[*i].uv).collect::<Vec<_>>()));
                if inside {
                    if k != 0.0 {
                        for i in h.iter() {
                            verts[*i].uv[0] += k;
                        }
                    }
                    break;
                }
            }
        }
    }

    if outers.is_empty() {
        return Vec::new();
    }
    let pts: Vec<[f64; 2]> = verts.iter().map(|v| v.uv).collect();
    let tris = triangulate_regions(&pts, &outers, &holes);
    refine(surf, verts, tris, pm, opts)
}

fn pos_xy(surf: &Surface, pm: &Param2, xy: [f64; 2]) -> Vec3 {
    let (u, v) = pm.to_uv(xy);
    surf.eval(u, v)
}

/// Scaled lower/upper limits of the non-periodic coordinate (poles).
fn pole_limits(surf: &Surface, rot: bool) -> Option<(f64, f64)> {
    if rot {
        return None;
    }
    let (_, mv) = surf.metric();
    let (lo, hi) = match surf {
        Surface::Sphere { .. } => (-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2),
        Surface::Cone { r, tan, .. } => {
            let apex = -r / tan;
            (apex, apex)
        }
        Surface::Revolution { .. } | Surface::Nurbs(_) => {
            let (_, _, a, b) = surf.sample_domain();
            (a, b)
        }
        _ => return None,
    };
    Some((lo * mv, hi * mv))
}

/// Triangulate the whole parameter domain of a closed surface.
fn full_domain(surf: &Surface, opts: &TessOptions) -> Vec<[Vec3; 3]> {
    let (u0, u1, v0, v1) = surf.sample_domain();
    let nu = ((u1 - u0) / opts.max_angle).ceil().max(8.0) as usize;
    let nv = ((v1 - v0) / opts.max_angle).ceil().max(4.0) as usize;
    let mut out = Vec::new();
    let p = |i: usize, j: usize| surf.eval(u0 + (u1 - u0) * i as f64 / nu as f64, v0 + (v1 - v0) * j as f64 / nv as f64);
    for i in 0..nu {
        for j in 0..nv {
            let (a, b, c, d) = (p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1));
            for t in [[a, b, c], [a, c, d]] {
                if (t[1] - t[0]).cross(t[2] - t[0]).length() > 0.0 {
                    out.push(t);
                }
            }
        }
    }
    out
}

/// Split interior edges until the surface is followed within tolerance,
/// with Delaunay edge flips in the scaled parameter plane.
fn refine(surf: &Surface, mut verts: Vec<V>, mut tris: Vec<[usize; 3]>, pm: Param2, opts: &TessOptions) -> Vec<[Vec3; 3]> {
    let pos = |v: &V| -> Vec3 { v.p.unwrap_or_else(|| pos_xy(surf, &pm, v.uv)) };
    let curved = !matches!(surf, Surface::Plane(_));
    // boundary edges of the polygon (never split or flipped)
    let edge_key = |a: usize, b: usize| if a < b { (a, b) } else { (b, a) };
    let mut boundary: std::collections::HashSet<(usize, usize)> = std::collections::HashSet::new();
    {
        let mut count: HashMap<(usize, usize), usize> = HashMap::new();
        for t in &tris {
            for k in 0..3 {
                *count.entry(edge_key(t[k], t[(k + 1) % 3])).or_default() += 1;
            }
        }
        for (e, c) in count {
            if c == 1 {
                boundary.insert(e);
            }
        }
    }
    let flip_pass = |verts: &Vec<V>, tris: &mut Vec<[usize; 3]>, boundary: &std::collections::HashSet<(usize, usize)>| {
        for _ in 0..8 {
            let mut edges: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::new();
            for (ti, t) in tris.iter().enumerate() {
                for k in 0..3 {
                    edges.entry(edge_key(t[k], t[(k + 1) % 3])).or_default().push((ti, k));
                }
            }
            let mut changed = false;
            let mut touched = vec![false; tris.len()];
            let mut edges: Vec<_> = edges.into_iter().collect();
            edges.sort_unstable_by_key(|x| x.0);
            for (e, ts) in edges {
                if ts.len() != 2 || boundary.contains(&e) {
                    continue;
                }
                let (t1, k1) = ts[0];
                let (t2, k2) = ts[1];
                if touched[t1] || touched[t2] {
                    continue;
                }
                let a = tris[t1][k1];
                let b = tris[t1][(k1 + 1) % 3];
                let c = tris[t1][(k1 + 2) % 3];
                let d = tris[t2][(k2 + 2) % 3];
                let (pa, pb, pc, pd) = (verts[a].uv, verts[b].uv, verts[c].uv, verts[d].uv);
                // flip if d is inside the circumcircle of (a, b, c) and the
                // quad is convex
                if !proper(pd, pb, pc) || !proper(pc, pa, pd) {
                    continue;
                }
                if incircle(pa, pb, pc, pd) > 1e-12 * (dist2(pa, pb) + dist2(pc, pd)).powi(2) {
                    tris[t1] = [c, a, d];
                    tris[t2] = [d, b, c];
                    touched[t1] = true;
                    touched[t2] = true;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
    };
    flip_pass(&verts, &mut tris, &boundary);
    if curved {
        for _ in 0..16 {
            let mut edges: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
            for (ti, t) in tris.iter().enumerate() {
                for k in 0..3 {
                    edges.entry(edge_key(t[k], t[(k + 1) % 3])).or_default().push(ti);
                }
            }
            let mut split: Vec<((usize, usize), Vec<usize>)> = Vec::new();
            let mut edges: Vec<_> = edges.into_iter().collect();
            edges.sort_unstable_by_key(|x| x.0);
            for (e, ts) in edges {
                if ts.len() != 2 || boundary.contains(&e) {
                    continue;
                }
                let (va, vb) = (verts[e.0], verts[e.1]);
                let mid = [(va.uv[0] + vb.uv[0]) / 2.0, (va.uv[1] + vb.uv[1]) / 2.0];
                let pmid = pos_xy(surf, &pm, mid);
                let chord = (pos(&va) + pos(&vb)) * 0.5;
                if (pmid - chord).length() > opts.chord_tolerance {
                    split.push((e, ts));
                }
            }
            if split.is_empty() || tris.len() > 200_000 {
                break;
            }
            let mut touched = vec![false; tris.len()];
            for (e, ts) in split {
                if ts.iter().any(|t| touched[*t]) {
                    continue;
                }
                let (va, vb) = (verts[e.0], verts[e.1]);
                let mid = [(va.uv[0] + vb.uv[0]) / 2.0, (va.uv[1] + vb.uv[1]) / 2.0];
                verts.push(V { uv: mid, p: None });
                let m = verts.len() - 1;
                for &ti in &ts {
                    touched[ti] = true;
                    let t = tris[ti];
                    let k = (0..3).find(|k| edge_key(t[*k], t[(k + 1) % 3]) == e).unwrap();
                    let (a, b, c) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
                    tris[ti] = [a, m, c];
                    tris.push([m, b, c]);
                    touched.push(true);
                }
            }
            flip_pass(&verts, &mut tris, &boundary);
        }
    }
    tris.iter()
        .map(|t| [pos(&verts[t[0]]), pos(&verts[t[1]]), pos(&verts[t[2]])])
        .filter(|t| (t[1] - t[0]).cross(t[2] - t[0]).length() > 1e-14)
        .collect()
}

fn incircle(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> f64 {
    let (adx, ady) = (a[0] - d[0], a[1] - d[1]);
    let (bdx, bdy) = (b[0] - d[0], b[1] - d[1]);
    let (cdx, cdy) = (c[0] - d[0], c[1] - d[1]);
    let ad = adx * adx + ady * ady;
    let bd = bdx * bdx + bdy * bdy;
    let cd = cdx * cdx + cdy * cdy;
    adx * (bdy * cd - bd * cdy) - ady * (bdx * cd - bd * cdx) + ad * (bdx * cdy - bdy * cdx)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn square_with_hole() {
        let pts = vec![[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0], [1.0, 1.0], [1.0, 3.0], [3.0, 3.0], [3.0, 1.0]];
        let tris = triangulate_regions(&pts, &[vec![0, 1, 2, 3]], &[vec![4, 5, 6, 7]]);
        let area: f64 = tris.iter().map(|t| cross(pts[t[0]], pts[t[1]], pts[t[2]]) / 2.0).sum();
        assert!((area - 12.0).abs() < 1e-9, "{area}");
    }

    #[test]
    fn strip_rectangle() {
        let mut pts = Vec::new();
        for i in 0..=32 {
            pts.push([31.4 - 62.8 * i as f64 / 32.0, 10.0]);
        }
        for i in 0..=32 {
            pts.push([-31.4 + 62.8 * i as f64 / 32.0, -10.0]);
        }
        let idx: Vec<usize> = (0..pts.len()).collect();
        let t = ear_clip(&pts, &idx);
        let area: f64 = t.iter().map(|t| cross(pts[t[0]], pts[t[1]], pts[t[2]]) / 2.0).sum();
        assert_eq!(t.len(), 64, "area {area}");
    }
}
