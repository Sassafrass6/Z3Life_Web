//! Cluster tracking for one family (parent + product, e.g. C + O) on the torus.
//!
//! At each check (every settle-window steps) the cells of the family are split into 8-connected clusters, and
//! each cluster is matched to the clusters of the previous check by overlap (cells occupied by the family at both
//! checks):
//! * each previous cluster's successor is the current cluster it overlaps most;
//! * a current cluster continues the track of the largest previous cluster whose successor it is; the other
//!   previous clusters with that successor end as "merged";
//! * a previous cluster that overlaps nothing ends as "died" at this check;
//! * a current cluster that continues no track starts a new one: "split" if it overlaps a previous cluster
//!   (whose successor is another cluster), "nucleated" otherwise ("initial" at the first check).
//! Tracks still open when the run stops are "alive" (censored at the stop step), unless the whole family went
//! extinct before the stop, in which case they end as "died" at the extinction step.

use std::collections::HashMap;

pub const END_ALIVE: u32 = 0;
pub const END_DIED: u32 = 1;
pub const END_MERGED: u32 = 2;
pub const BORN_INITIAL: u32 = 0;
pub const BORN_NUCLEATED: u32 = 1;
pub const BORN_SPLIT: u32 = 2;

#[derive(Clone, Debug)]
pub struct Track {
    pub born: u32,
    pub born_kind: u32,
    pub end: Option<u32>,
    pub end_kind: u32,
    pub size0: u32,
    pub max_size: u32,
}

#[derive(Default)]
pub struct Tracker {
    labels: Vec<u32>, // previous check: cluster label per cell (0 = not in the family)
    track_of: Vec<usize>, // previous check: track index per label (index 0 unused)
    sizes: Vec<u32>,
    pub tracks: Vec<Track>,
    pub checks: u32,
    lin: Vec<usize>, // union-find over tracks: lineages (joined by splits and merges)
    /// per check: [step, clusters, clusters of >= 4 cells, cells in the family, largest cluster]
    pub series: Vec<[u32; 5]>,
}

/// A lineage: a cluster with everything that split from it or merged with it.
#[derive(Clone, Debug)]
pub struct Lineage {
    pub born: u32,
    pub born_kind: u32,
    pub size0: u32,
    /// last step any member was alive; None if a member is alive at the stop
    pub end: Option<u32>,
    pub max_size: u32,
    pub n_tracks: u32,
}

fn find(p: &mut [u32], mut x: u32) -> u32 {
    while p[x as usize] != x {
        p[x as usize] = p[p[x as usize] as usize];
        x = p[x as usize];
    }
    x
}

/// 8-connected labels on the torus for cells with mask[type] set: (labels 1..=k per cell, 0 elsewhere; sizes[label]).
pub fn label(x: &[u8], l: usize, mask: [bool; 8]) -> (Vec<u32>, Vec<u32>) {
    let n = l * l;
    let mut par: Vec<u32> = (0..n as u32).collect();
    let on = |i: usize| mask[(x[i] & 7) as usize];
    for y in 0..l {
        for xx in 0..l {
            let i = y * l + xx;
            if !on(i) {
                continue;
            }
            let ym = if y == 0 { l - 1 } else { y - 1 };
            let xm = if xx == 0 { l - 1 } else { xx - 1 };
            let xp = if xx + 1 == l { 0 } else { xx + 1 };
            // W, NW, N, NE (the wrap-around joins are handled by the same unions)
            for j in [y * l + xm, ym * l + xm, ym * l + xx, ym * l + xp] {
                if on(j) {
                    let (a, b) = (find(&mut par, i as u32), find(&mut par, j as u32));
                    if a != b {
                        par[a.max(b) as usize] = a.min(b);
                    }
                }
            }
        }
    }
    let mut lab = vec![0u32; n];
    let mut root_lab: HashMap<u32, u32> = HashMap::new();
    let mut sizes = vec![0u32];
    for i in 0..n {
        if on(i) {
            let r = find(&mut par, i as u32);
            let k = *root_lab.entry(r).or_insert_with(|| {
                sizes.push(0);
                (sizes.len() - 1) as u32
            });
            lab[i] = k;
            sizes[k as usize] += 1;
        }
    }
    (lab, sizes)
}

impl Tracker {
    pub fn update(&mut self, x: &[u8], l: usize, mask: [bool; 8], t: u32) {
        let (lab, sizes) = label(x, l, mask);
        let k_cur = sizes.len() - 1;
        self.series.push([t, k_cur as u32, sizes[1..].iter().filter(|&&z| z >= 4).count() as u32, sizes[1..].iter().sum(), sizes[1..].iter().copied().max().unwrap_or(0)]);
        let mut track_of = vec![usize::MAX; k_cur + 1];
        if self.checks == 0 {
            for c in 1..=k_cur {
                self.tracks.push(Track { born: t, born_kind: BORN_INITIAL, end: None, end_kind: END_ALIVE, size0: sizes[c], max_size: sizes[c] });
                track_of[c] = self.tracks.len() - 1;
                self.lin.push(self.tracks.len() - 1);
            }
        } else {
            let k_prev = self.sizes.len() - 1;
            // overlaps (prev, cur) -> cells
            let mut ov: HashMap<(u32, u32), u32> = HashMap::new();
            for i in 0..lab.len() {
                let (p, c) = (self.labels[i], lab[i]);
                if p != 0 && c != 0 {
                    *ov.entry((p, c)).or_insert(0) += 1;
                }
            }
            let mut succ = vec![(0u32, 0u32); k_prev + 1]; // (cur, overlap)
            let mut pred = vec![(0u32, 0u32); k_cur + 1]; // (prev, overlap): the previous cluster a current one overlaps most
            for (&(p, c), &v) in &ov {
                let s = &mut succ[p as usize];
                if v > s.1 || (v == s.1 && c < s.0) {
                    *s = (c, v);
                }
                let q = &mut pred[c as usize];
                if v > q.1 || (v == q.1 && p < q.0) {
                    *q = (p, v);
                }
            }
            // heir of each current cluster: the largest previous cluster whose successor it is
            let mut heir = vec![0u32; k_cur + 1];
            for p in 1..=k_prev {
                let c = succ[p].0 as usize;
                if c == 0 {
                    continue;
                }
                let h = heir[c] as usize;
                if h == 0 || self.sizes[p] > self.sizes[h] || (self.sizes[p] == self.sizes[h] && p < h) {
                    heir[c] = p as u32;
                }
            }
            for p in 1..=k_prev {
                let tr = self.track_of[p];
                let c = succ[p].0 as usize;
                if c == 0 {
                    self.tracks[tr].end = Some(t);
                    self.tracks[tr].end_kind = END_DIED;
                } else if heir[c] as usize != p {
                    self.tracks[tr].end = Some(t);
                    self.tracks[tr].end_kind = END_MERGED;
                    // a merge joins the two lineages
                    let heir_tr = self.track_of[heir[c] as usize];
                    self.union(tr, heir_tr);
                }
            }
            for c in 1..=k_cur {
                if heir[c] != 0 {
                    let tr = self.track_of[heir[c] as usize];
                    self.tracks[tr].max_size = self.tracks[tr].max_size.max(sizes[c]);
                    track_of[c] = tr;
                } else {
                    let p = pred[c].0 as usize;
                    let kind = if p != 0 { BORN_SPLIT } else { BORN_NUCLEATED };
                    self.tracks.push(Track { born: t, born_kind: kind, end: None, end_kind: END_ALIVE, size0: sizes[c], max_size: sizes[c] });
                    let tr = self.tracks.len() - 1;
                    self.lin.push(tr);
                    if p != 0 {
                        // a split piece stays in its parent's lineage
                        let pt = self.track_of[p];
                        self.union(tr, pt);
                    }
                    track_of[c] = tr;
                }
            }
        }
        self.labels = lab;
        self.track_of = track_of;
        self.sizes = sizes;
        self.checks += 1;
    }

    fn root(&mut self, mut x: usize) -> usize {
        while self.lin[x] != x {
            self.lin[x] = self.lin[self.lin[x]];
            x = self.lin[x];
        }
        x
    }

    fn union(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.root(a), self.root(b));
        if ra != rb {
            // the older track is the root, so a lineage keeps its first member's birth
            self.lin[ra.max(rb)] = ra.min(rb);
        }
    }

    /// Lineages, in order of their first member. Call after `finish`.
    pub fn lineages(&mut self) -> Vec<Lineage> {
        let mut out: Vec<Lineage> = vec![];
        let mut at: HashMap<usize, usize> = HashMap::new();
        for i in 0..self.tracks.len() {
            let r = self.root(i);
            let t = &self.tracks[i];
            match at.get(&r) {
                None => {
                    at.insert(r, out.len());
                    out.push(Lineage { born: t.born, born_kind: t.born_kind, size0: t.size0, end: t.end, max_size: t.max_size, n_tracks: 1 });
                }
                Some(&k) => {
                    let g = &mut out[k];
                    g.end = match (g.end, t.end) {
                        (Some(a), Some(b)) => Some(a.max(b)),
                        _ => None,
                    };
                    g.max_size = g.max_size.max(t.max_size);
                    g.n_tracks += 1;
                }
            }
        }
        out
    }

    /// Close the open tracks: died at `extinct` if the family went extinct, else left alive (censored).
    pub fn finish(&mut self, extinct: Option<u32>) {
        for tr in self.tracks.iter_mut().filter(|tr| tr.end.is_none()) {
            if let Some(te) = extinct {
                tr.end = Some(te);
                tr.end_kind = END_DIED;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid(l: usize, cells: &[(usize, usize)]) -> Vec<u8> {
        let mut x = vec![0u8; l * l];
        for &(y, xx) in cells {
            x[y * l + xx] = 3;
        }
        x
    }

    #[test]
    fn labels_wrap_and_diagonals() {
        let mask = [false, false, false, true, true, false, false, false];
        // two cells joined across the corner of the torus, one isolated cell
        let x = grid(8, &[(0, 0), (7, 7), (4, 4)]);
        let (_, sizes) = label(&x, 8, mask);
        let mut s = sizes[1..].to_vec();
        s.sort();
        assert_eq!(s, vec![1, 2]);
    }

    #[test]
    fn track_merge_death_split() {
        let mask = [false, false, false, true, true, false, false, false];
        let l = 16;
        let mut tk = Tracker::default();
        // t=1: blob A (3 cells), blob B (2 cells), blob C (1 cell)
        tk.update(&grid(l, &[(1, 1), (1, 2), (1, 3), (1, 6), (1, 7), (10, 10)]), l, mask, 1);
        // t=2: A and B joined into one (A's cells + bridge + B's cells), C gone, D nucleates
        tk.update(&grid(l, &[(1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (1, 7), (12, 3)]), l, mask, 2);
        assert_eq!(tk.tracks.len(), 4);
        let a = &tk.tracks[0];
        assert!(a.end.is_none() && a.max_size == 7);
        let ends: Vec<(u32, Option<u32>)> = tk.tracks[1..3].iter().map(|t| (t.end_kind, t.end)).collect();
        assert!(ends.contains(&(END_MERGED, Some(2))) && ends.contains(&(END_DIED, Some(2))));
        assert_eq!(tk.tracks[3].born_kind, BORN_NUCLEATED);
        // t=3: the merged blob splits in two; the larger part keeps the track
        tk.update(&grid(l, &[(1, 1), (1, 2), (1, 3), (1, 4), (1, 6), (1, 7)]), l, mask, 3);
        assert!(tk.tracks[0].end.is_none());
        assert_eq!(tk.tracks.last().unwrap().born_kind, BORN_SPLIT);
        tk.finish(Some(5));
        assert!(tk.tracks.iter().all(|t| t.end.is_some()));
    }
}
