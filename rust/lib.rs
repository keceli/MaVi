//! Matrix-free projection of sums of products on a capped product basis.
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::{exceptions::PyValueError, prelude::*};
use rayon::prelude::*;
use std::{collections::HashMap, sync::Arc};

type State = Arc<[u16]>;

type Factor = (usize, Vec<Vec<(u16, f64)>>);
type RawTerm = (f64, Vec<(usize, Vec<Vec<f64>>)>);

#[pyclass]
struct ProductSpace {
    states: Vec<State>,
    index: HashMap<State, usize>,
    terms: Vec<(f64, Vec<Factor>)>,
}

fn generate(
    states: &mut Vec<State>,
    state: &mut [u16],
    sizes: &[u16],
    total: usize,
    active: usize,
    limit: usize,
) -> PyResult<()> {
    if sizes.is_empty() || total == 0 || active == 0 {
        if states.len() >= limit {
            return Err(PyValueError::new_err("seed exceeds max_states"));
        }
        states.push(Arc::from(&*state));
        return Ok(());
    }
    let i = state.len() - sizes.len();
    for n in 0..sizes[0] {
        if usize::from(n) > total { break; }
        state[i] = n;
        generate(
            states, state, &sizes[1..],
            total - usize::from(n), active - usize::from(n != 0), limit,
        )?;
    }
    state[i] = 0;
    Ok(())
}

impl ProductSpace {
    // Traverse only the nonzero rows of local factors, restoring the scratch
    // state after each visit. Destinations outside the projection contribute zero.
    fn contract(&self, state: &mut [u16], factors: &[Factor], x: &[f64]) -> f64 {
        let Some(((i, rows), rest)) = factors.split_first() else {
            return self.index.get(state).map_or(0., |&j| x[j]);
        };
        let old = state[*i];
        let mut value = 0.;
        for &(n, a) in &rows[usize::from(old)] {
            state[*i] = n;
            value += a * self.contract(state, rest, x);
        }
        state[*i] = old;
        value
    }

    fn apply(&self, x: &[f64]) -> Vec<f64> {
        let row = |state: &State| {
            let mut scratch = state.to_vec();
            self.terms.iter()
                .map(|(c, factors)| c * self.contract(&mut scratch, factors, x))
                .sum()
        };
        if x.len() < 2048 {
            self.states.iter().map(row).collect()
        } else {
            self.states.par_iter().map(row).collect()
        }
    }
}

struct Candidate {
    score: f64,
    coupling: Vec<f64>,
}

// Accumulate all terms connecting the same pair before testing |H_ai c_ir|.
// A separate per-source map prevents interference from different CI parents.
fn connections(
    state: &mut [u16],
    factors: &[Factor],
    value: f64,
    row: &mut HashMap<Vec<u16>, f64>,
) {
    let Some(((i, rows), rest)) = factors.split_first() else {
        *row.entry(state.to_vec()).or_default() += value;
        return;
    };
    let old = state[*i];
    for &(n, a) in &rows[usize::from(old)] {
        state[*i] = n;
        connections(state, rest, a * value, row);
    }
    state[*i] = old;
}

impl ProductSpace {
    fn diagonal(&self, state: &[u16]) -> f64 {
        self.terms.iter().map(|(c, factors)| {
            factors.iter().fold(*c, |value, (i, rows)| {
                let n = state[*i];
                let row = &rows[usize::from(n)];
                match row.binary_search_by_key(&n, |&(j, _)| j) {
                    Ok(k) => value * row[k].1,
                    Err(_) => 0.,
                }
            })
        }).sum()
    }

    fn candidates(
        &self, vectors: &numpy::ndarray::Array2<f64>, total: usize, active: usize,
    ) -> HashMap<Vec<u16>, Candidate> {
        let mut external = HashMap::new();
        let mut row = HashMap::new();
        for (state, coeff) in self.states.iter().zip(vectors.rows()) {
            let largest = coeff.iter().map(|v| v.abs()).fold(0., f64::max);
            if largest == 0. { continue; }
            let mut scratch = state.to_vec();
            for (c, factors) in &self.terms {
                connections(&mut scratch, factors, *c, &mut row);
            }
            for (dest, h) in row.drain() {
                if h == 0. || self.index.contains_key(dest.as_slice())
                    || dest.iter().map(|&n| usize::from(n)).sum::<usize>() > total
                    || dest.iter().filter(|&&n| n != 0).count() > active {
                    continue;
                }
                let a = external.entry(dest).or_insert_with(|| Candidate {
                    score: 0., coupling: vec![0.; coeff.len()],
                });
                a.score = a.score.max(h.abs() * largest);
                for (sum, v) in a.coupling.iter_mut().zip(coeff) {
                    *sum += h * v;
                }
            }
        }
        external
    }
}

#[pymethods]
impl ProductSpace {
    #[new]
    #[pyo3(signature = (sizes, total, active, raw, max_states=None))]
    fn new(
        sizes: Vec<u16>, total: usize, active: usize, raw: Vec<RawTerm>,
        max_states: Option<usize>,
    ) -> PyResult<Self> {
        if sizes.is_empty() || sizes.contains(&0) || sizes.len() > 1024 {
            return Err(PyValueError::new_err("expected 1..1024 modes of positive size"));
        }
        let mut terms = vec![];
        for (c, factors) in raw {
            let mut local = vec![];
            let mut last = None;
            for (i, matrix) in factors {
                if i >= sizes.len() || last.is_some_and(|j| i <= j)
                    || matrix.len() != usize::from(sizes[i])
                    || matrix.iter().any(|r| r.len() != matrix.len()) {
                    return Err(PyValueError::new_err("invalid factor shape or mode ordering"));
                }
                last = Some(i);
                let rows = matrix.into_iter().map(|r| {
                    r.into_iter().enumerate()
                        .filter(|(_, a)| *a != 0.)
                        .map(|(n, a)| (n as u16, a))
                        .collect()
                }).collect();
                local.push((i, rows));
            }
            terms.push((c, local));
        }
        let mut states = Vec::new();
        generate(
            &mut states, &mut vec![0; sizes.len()], &sizes, total, active,
            max_states.unwrap_or(usize::MAX),
        )?;
        let index = states.iter().enumerate().map(|(i, s)| (s.clone(), i)).collect();
        Ok(Self { states, index, terms })
    }

    fn __len__(&self) -> usize {
        self.states.len()
    }

    fn states(&self) -> Vec<Vec<u16>> {
        self.states.iter().map(|s| s.to_vec()).collect()
    }

    #[allow(clippy::too_many_arguments)]
    fn _select(
        &mut self, py: Python<'_>, vectors: PyReadonlyArray2<'_, f64>, energies: Vec<f64>,
        total: usize, active: usize, threshold: f64, max_states: usize,
        pt2: bool, denominator_tol: f64,
    ) -> PyResult<(usize, usize, Vec<f64>)> {
        let vectors = vectors.as_array();
        if vectors.dim() != (self.states.len(), energies.len()) || energies.is_empty() {
            return Err(PyValueError::new_err("inconsistent CI vectors"));
        }
        let vectors = vectors.to_owned();
        py.detach(|| {
            let external = self.candidates(&vectors, total, active);
            let count = external.len();
            let mut add = Vec::new();
            let mut correction = vec![0.; energies.len()];
            for (dest, a) in external {
                if a.score > threshold {
                    add.push(dest);
                } else if pt2 {
                    let diagonal = self.diagonal(&dest);
                    for (r, h) in a.coupling.iter().enumerate() {
                        if *h == 0. { continue; }
                        let gap = energies[r] - diagonal;
                        if gap.abs() <= denominator_tol {
                            // Promote intruders and recompute all roots before PT2.
                            add.push(dest);
                            break;
                        }
                        correction[r] += h * h / gap;
                    }
                }
            }
            if self.states.len() + add.len() > max_states {
                return Err(PyValueError::new_err("selection exceeds max_states"));
            }
            let added = add.len();
            if added > 0 {
                correction.clear();
                add.sort_unstable();
                for dest in add {
                    let state = State::from(dest);
                    self.index.insert(state.clone(), self.states.len());
                    self.states.push(state);
                }
            }
            Ok((added, count, correction))
        })
    }

    fn matvec<'py>(&self, py: Python<'py>, x: PyReadonlyArray1<'py, f64>) -> PyResult<Bound<'py, PyArray1<f64>>> {
        if x.as_array().len() != self.index.len() {
            return Err(PyValueError::new_err("wrong vector length"));
        }
        let values = x.as_array().to_vec();
        Ok(py.detach(|| self.apply(&values)).into_pyarray(py))
    }
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<ProductSpace>()
}
