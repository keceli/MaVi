//! Matrix-free projection of sums of products on a capped product basis.
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::{exceptions::PyValueError, prelude::*};
use rayon::prelude::*;
use std::{collections::HashMap, sync::Arc};

type State = Arc<[u16]>;

type Factor = (usize, Vec<Vec<(u16, f64)>>);
type RawTerm = (f64, Vec<(usize, Vec<Vec<f64>>)>);

#[pyclass(frozen)]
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
) {
    if sizes.is_empty() || total == 0 || active == 0 {
        states.push(Arc::from(&*state));
        return;
    }
    let i = state.len() - sizes.len();
    for n in 0..sizes[0] {
        if usize::from(n) > total { break; }
        state[i] = n;
        generate(
            states, state, &sizes[1..],
            total - usize::from(n), active - usize::from(n != 0),
        );
    }
    state[i] = 0;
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

#[pymethods]
impl ProductSpace {
    #[new]
    fn new(sizes: Vec<u16>, total: usize, active: usize, raw: Vec<RawTerm>) -> PyResult<Self> {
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
        generate(&mut states, &mut vec![0; sizes.len()], &sizes, total, active);
        let index = states.iter().enumerate().map(|(i, s)| (s.clone(), i)).collect();
        Ok(Self { states, index, terms })
    }

    fn __len__(&self) -> usize {
        self.states.len()
    }

    fn states(&self) -> Vec<Vec<u16>> {
        self.states.iter().map(|s| s.to_vec()).collect()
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
