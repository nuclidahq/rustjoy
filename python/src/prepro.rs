//! Python bindings of `rustjoy::prepro` (exposed as `rustjoy.prustpro`).
//!
//! Each function runs without the GIL (`py.detach`) and returns new `Tape`
//! objects (or dicts of tapes/bytes) without modifying its inputs.

use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};

use njoy::prepro::{
    self, FixupOpts, GroupieOpts, LegendOpts, LinearOpts, MergerOpts, MixerOpts, PreproTapeOutput, RecentOpts,
    Sigma1Opts, SixpakOpts, SpectraOpts, VirginOpts,
};
use njoy::prustpro::PreproError;

use crate::{get, Tape};

/// A Python `rustjoy.errors.PreproError` with the fields of `e`.
pub(crate) fn prepro_error_with(py: Python<'_>, e: PreproError, step: Option<(usize, String)>) -> PyErr {
    let text = match &step {
        Some((p, s)) => format!("operation {} ({}): {}", p, s, e),
        None => e.to_string(),
    };
    let make = || -> PyResult<PyErr> {
        let v = py.import("rustjoy.errors")?.getattr("PreproError")?.call1((text.clone(),))?;
        v.setattr("program", &e.program)?;
        v.setattr("message", &e.message)?;
        v.setattr("exit_code", e.exit_code)?;
        v.setattr("listing", String::from_utf8_lossy(&e.listing))?;
        v.setattr("terminal", String::from_utf8_lossy(&e.terminal))?;
        let files = PyDict::new(py);
        for (name, bytes) in &e.files {
            files.set_item(name, PyBytes::new(py, bytes))?;
        }
        v.setattr("files", files)?;
        let (position, name) = match step {
            Some((p, s)) => (Some(p), Some(s)),
            None => (None, None),
        };
        v.setattr("position", position)?;
        v.setattr("step", name.clone())?;
        v.setattr("operation", name)?;
        Ok(PyErr::from_value(v))
    };
    make().unwrap_or_else(|e| e)
}

fn run<T: Send>(py: Python<'_>, f: impl FnOnce() -> Result<T, PreproError> + Send) -> PyResult<T> {
    py.detach(f).map_err(|e| prepro_error_with(py, e, None))
}

fn tape_from_prepro(o: PreproTapeOutput) -> Tape {
    Tape::from_run(o.tape, &o.listing, &o.terminal)
}

/// Run any PREPRO program in memory with virtual input files (`dict[str, bytes]`).
/// Returns a dict `{"files": dict[str, bytes], "listing": str, "terminal": str}`.
#[pyfunction]
fn prepro_run<'py>(
    py: Python<'py>,
    program: &str,
    files: &Bound<'py, PyDict>,
) -> PyResult<Bound<'py, PyDict>> {
    let mut in_files = Vec::with_capacity(files.len());
    for (k, v) in files.iter() {
        let name: String = k.extract()?;
        let data: Vec<u8> = v.extract()?;
        in_files.push((name, data));
    }
    let prog = program.to_string();
    let out = run(py, move || prepro::run_program(&prog, &in_files))?;
    let d = PyDict::new(py);
    let out_files = PyDict::new(py);
    for (name, bytes) in &out.files {
        out_files.set_item(name, PyBytes::new(py, bytes))?;
    }
    d.set_item("files", out_files)?;
    d.set_item("listing", String::from_utf8_lossy(&out.listing))?;
    d.set_item("terminal", String::from_utf8_lossy(&out.terminal))?;
    Ok(d)
}

#[pyfunction]
fn prepro_endf2c(py: Python<'_>, endf: &Bound<'_, Tape>) -> PyResult<Tape> {
    let t = get(endf);
    run(py, || prepro::endf2c(&t)).map(tape_from_prepro)
}

#[pyfunction]
fn prepro_activate(py: Python<'_>, endf: &Bound<'_, Tape>) -> PyResult<Tape> {
    let t = get(endf);
    run(py, || prepro::activate(&t)).map(tape_from_prepro)
}

#[pyfunction]
fn prepro_dictin(py: Python<'_>, endf: &Bound<'_, Tape>) -> PyResult<Tape> {
    let t = get(endf);
    run(py, || prepro::dictin(&t)).map(tape_from_prepro)
}

#[pyfunction]
#[pyo3(signature = (endf, *, tolerance=0.001, tolerance_table=Vec::new(), minimum_cross_section=1.0e-30,
                    keep_evaluated=true, add_comments=true, monitor=false, ranges=Vec::new(), by_za=false))]
#[allow(clippy::too_many_arguments)]
fn prepro_linear(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    tolerance: f64,
    tolerance_table: Vec<(f64, f64)>,
    minimum_cross_section: f64,
    keep_evaluated: bool,
    add_comments: bool,
    monitor: bool,
    ranges: Vec<(i32, i32, i32, i32, i32, i32)>,
    by_za: bool,
) -> PyResult<Tape> {
    let t = get(endf);
    let opts = LinearOpts {
        tolerance,
        tolerance_table,
        minimum_cross_section,
        keep_evaluated,
        add_comments,
        monitor,
        ranges,
        by_za,
    };
    run(py, || prepro::linear(&t, &opts)).map(tape_from_prepro)
}

#[pyfunction]
#[pyo3(signature = (endf, *, tolerance=0.001, tolerance_table=Vec::new(), minimum_cross_section=1.0e-30,
                    output_no_background=true, make_non_negative=true, edit_mode=0, monitor=false,
                    ranges=Vec::new(), by_za=false))]
#[allow(clippy::too_many_arguments)]
fn prepro_recent(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    tolerance: f64,
    tolerance_table: Vec<(f64, f64)>,
    minimum_cross_section: f64,
    output_no_background: bool,
    make_non_negative: bool,
    edit_mode: i32,
    monitor: bool,
    ranges: Vec<(i32, i32)>,
    by_za: bool,
) -> PyResult<Tape> {
    let t = get(endf);
    let opts = RecentOpts {
        tolerance,
        tolerance_table,
        minimum_cross_section,
        output_no_background,
        make_non_negative,
        edit_mode,
        monitor,
        ranges,
        by_za,
    };
    run(py, || prepro::recent(&t, &opts)).map(tape_from_prepro)
}

#[pyfunction]
#[pyo3(signature = (endf, *, temperature=293.6, tolerance=0.001, tolerance_table=Vec::new(),
                    minimum_cross_section=1.0e-30, make_non_negative=true, broaden_unresolved=false,
                    monitor=false, ranges=Vec::new(), by_za=false))]
#[allow(clippy::too_many_arguments)]
fn prepro_sigma1(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    temperature: f64,
    tolerance: f64,
    tolerance_table: Vec<(f64, f64)>,
    minimum_cross_section: f64,
    make_non_negative: bool,
    broaden_unresolved: bool,
    monitor: bool,
    ranges: Vec<(i32, i32)>,
    by_za: bool,
) -> PyResult<Tape> {
    let t = get(endf);
    let opts = Sigma1Opts {
        temperature,
        tolerance,
        tolerance_table,
        minimum_cross_section,
        make_non_negative,
        broaden_unresolved,
        monitor,
        ranges,
        by_za,
    };
    run(py, || prepro::sigma1(&t, &opts)).map(tape_from_prepro)
}

#[pyfunction]
#[pyo3(signature = (endf, *, tolerance=0.001, max_cosines=0, tabulated_mode=1, legendre_mode=1,
                    negative_fix=0, coef_tests=false))]
#[allow(clippy::too_many_arguments)]
fn prepro_legend(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    tolerance: f64,
    max_cosines: i32,
    tabulated_mode: i32,
    legendre_mode: i32,
    negative_fix: i32,
    coef_tests: bool,
) -> PyResult<Tape> {
    let t = get(endf);
    let opts = LegendOpts { tolerance, max_cosines, tabulated_mode, legendre_mode, negative_fix, coef_tests };
    run(py, || prepro::legend(&t, &opts)).map(tape_from_prepro)
}

#[pyfunction]
#[pyo3(signature = (endf, *, delete_mode=0, reconstruct_mode=2, make_non_negative=true,
                    delete_out_of_order=true, delete_duplicates=true, check_order=true,
                    check_legal_mf_mt=true, create_missing=true, insert_points=false,
                    uniform_grid=false, delete_zero_sections=true, rules=Vec::new(), raw_input=None))]
#[allow(clippy::too_many_arguments)]
fn prepro_fixup(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    delete_mode: i32,
    reconstruct_mode: i32,
    make_non_negative: bool,
    delete_out_of_order: bool,
    delete_duplicates: bool,
    check_order: bool,
    check_legal_mf_mt: bool,
    create_missing: bool,
    insert_points: bool,
    uniform_grid: bool,
    delete_zero_sections: bool,
    rules: Vec<String>,
    raw_input: Option<String>,
) -> PyResult<Tape> {
    let t = get(endf);
    let opts = FixupOpts {
        delete_mode,
        reconstruct_mode,
        make_non_negative,
        delete_out_of_order,
        delete_duplicates,
        check_order,
        check_legal_mf_mt,
        create_missing,
        insert_points,
        uniform_grid,
        delete_zero_sections,
        rules,
        raw_input,
    };
    run(py, || prepro::fixup(&t, &opts)).map(tape_from_prepro)
}

#[pyfunction]
#[pyo3(signature = (endf, *, tolerance=0.001, tolerance_table=Vec::new(), min_spectrum=0.0,
                    keep_evaluated=true, monitor=false, ranges=Vec::new(), by_za=false))]
#[allow(clippy::too_many_arguments)]
fn prepro_spectra(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    tolerance: f64,
    tolerance_table: Vec<(f64, f64)>,
    min_spectrum: f64,
    keep_evaluated: bool,
    monitor: bool,
    ranges: Vec<(i32, i32, i32, i32, i32, i32)>,
    by_za: bool,
) -> PyResult<Tape> {
    let t = get(endf);
    let opts = SpectraOpts { tolerance, tolerance_table, min_spectrum, keep_evaluated, monitor, ranges, by_za };
    run(py, || prepro::spectra(&t, &opts)).map(tape_from_prepro)
}

#[pyfunction]
#[pyo3(signature = (endf, *, ranges=Vec::new()))]
fn prepro_sixpak<'py>(
    py: Python<'py>,
    endf: &Bound<'py, Tape>,
    ranges: Vec<(i32, i32, i32, i32)>,
) -> PyResult<Bound<'py, PyDict>> {
    let t = get(endf);
    let opts = SixpakOpts { ranges };
    let out = run(py, || prepro::sixpak(&t, &opts))?;
    let d = PyDict::new(py);
    let set = |key: &str, opt: Option<njoy::tape::Tape>| -> PyResult<()> {
        match opt {
            Some(tp) => d.set_item(key, Tape::from_run(tp, &out.listing, &out.terminal)),
            None => d.set_item(key, py.None()),
        }
    };
    set("mf3", out.mf3)?;
    set("mf4", out.mf4)?;
    set("mf5", out.mf5)?;
    set("mf9", out.mf9)?;
    set("mf12", out.mf12)?;
    set("mf14", out.mf14)?;
    set("mf15", out.mf15)?;
    d.set_item("listing", String::from_utf8_lossy(&out.listing))?;
    d.set_item("terminal", String::from_utf8_lossy(&out.terminal))?;
    Ok(d)
}

#[pyfunction]
#[pyo3(signature = (endf, *, group_structure=-11, group_bounds=Vec::new(), band_method=2,
                    weight_spectrum=0, tolerance=0.001, sigma0_option=0, extend_low=false,
                    by_za=false, output_options=[1, 1, 1, 1, 1], maxwellian_temp=0.0,
                    library_id="", ranges=Vec::new(), raw_input=None))]
#[allow(clippy::too_many_arguments)]
fn prepro_groupie<'py>(
    py: Python<'py>,
    endf: &Bound<'py, Tape>,
    group_structure: i32,
    group_bounds: Vec<f64>,
    band_method: i32,
    weight_spectrum: i32,
    tolerance: f64,
    sigma0_option: i32,
    extend_low: bool,
    by_za: bool,
    output_options: [i32; 5],
    maxwellian_temp: f64,
    library_id: &str,
    ranges: Vec<(i32, i32, i32, i32, i32, i32)>,
    raw_input: Option<String>,
) -> PyResult<Bound<'py, PyDict>> {
    let t = get(endf);
    let opts = GroupieOpts {
        group_structure,
        group_bounds,
        band_method,
        weight_spectrum,
        tolerance,
        sigma0_option,
        extend_low,
        by_za,
        output_options,
        maxwellian_temp,
        library_id: library_id.to_string(),
        ranges,
        raw_input,
    };
    let out = run(py, || prepro::groupie(&t, &opts))?;
    let d = PyDict::new(py);
    d.set_item("tape", Tape::from_run(out.tape, &out.listing, &out.terminal))?;
    match out.plottab {
        Some(b) => d.set_item("plottab", PyBytes::new(py, &b))?,
        None => d.set_item("plottab", py.None())?,
    }
    d.set_item("listing", String::from_utf8_lossy(&out.listing))?;
    d.set_item("terminal", String::from_utf8_lossy(&out.terminal))?;
    Ok(d)
}

#[pyfunction]
#[pyo3(signature = (endf, *, za_total=0, mt_total=1, density_total=1.0, za_reaction=0, mt_reaction=0,
                    density_reaction=1.0, thicknesses=vec![1.0], group_structure=-10,
                    weight_spectrum=-1, temperature=293.6, flux_norm=1.0, spectrum_norm=1.0,
                    title=("VIRGIN calculation".to_string(), String::new()), raw_input=None))]
#[allow(clippy::too_many_arguments)]
fn prepro_virgin<'py>(
    py: Python<'py>,
    endf: &Bound<'py, Tape>,
    za_total: i32,
    mt_total: i32,
    density_total: f64,
    za_reaction: i32,
    mt_reaction: i32,
    density_reaction: f64,
    thicknesses: Vec<f64>,
    group_structure: i32,
    weight_spectrum: i32,
    temperature: f64,
    flux_norm: f64,
    spectrum_norm: f64,
    title: (String, String),
    raw_input: Option<String>,
) -> PyResult<Bound<'py, PyDict>> {
    let t = get(endf);
    let opts = VirginOpts {
        title: [title.0, title.1],
        za_total,
        mt_total,
        density_total,
        za_reaction,
        mt_reaction,
        density_reaction,
        thicknesses,
        group_structure,
        weight_spectrum,
        temperature,
        flux_norm,
        spectrum_norm,
        raw_input,
        ..Default::default()
    };
    let out = run(py, || prepro::virgin(&t, &opts))?;
    let d = PyDict::new(py);
    match out.plottab {
        Some(b) => d.set_item("plottab", PyBytes::new(py, &b))?,
        None => d.set_item("plottab", py.None())?,
    }
    d.set_item("listing", String::from_utf8_lossy(&out.listing))?;
    d.set_item("terminal", String::from_utf8_lossy(&out.terminal))?;
    Ok(d)
}

#[pyfunction]
#[pyo3(signature = (tapes, *, label="MERGED ENDF TAPE", tape_number=1, by_za=false, requests=Vec::new()))]
fn prepro_merger(
    py: Python<'_>,
    tapes: Vec<Bound<'_, Tape>>,
    label: &str,
    tape_number: i32,
    by_za: bool,
    requests: Vec<(i32, i32, i32, i32, i32, i32)>,
) -> PyResult<Tape> {
    let ts: Vec<njoy::tape::Tape> = tapes.iter().map(get).collect();
    let opts = MergerOpts { label: label.to_string(), tape_number, by_za, requests };
    run(py, move || {
        let refs: Vec<&njoy::tape::Tape> = ts.iter().collect();
        prepro::merger(&refs, &opts)
    })
    .map(tape_from_prepro)
}

#[pyfunction]
#[pyo3(signature = (endf, *, components, za=1, mat=1, mf=3, mt=1, by_atoms=true,
                    title=("MIXER composite material".to_string(), String::new())))]
#[allow(clippy::too_many_arguments)]
fn prepro_mixer(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    components: Vec<(i32, i32, f64)>,
    za: i32,
    mat: i32,
    mf: i32,
    mt: i32,
    by_atoms: bool,
    title: (String, String),
) -> PyResult<Tape> {
    let t = get(endf);
    let opts = MixerOpts { title: [title.0, title.1], za, mat, mf, mt, by_atoms, components };
    run(py, || prepro::mixer(&t, &opts)).map(tape_from_prepro)
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(prepro_run, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_endf2c, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_activate, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_dictin, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_linear, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_recent, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_sigma1, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_legend, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_fixup, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_spectra, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_sixpak, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_groupie, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_virgin, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_merger, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_mixer, m)?)?;
    Ok(())
}
