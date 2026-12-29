//! Orchestration of the end-to-end pipeline.
//!
//! This module wires the stages together and contains no domain algorithms.

use std::collections::{BTreeMap, HashMap};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use rayon::prelude::*;

use crate::allele_catalog::{self, CatalogConfig, CatalogDiagnostics};
use crate::amplicut_stage::{self, locus_fastq};
use crate::cli::{CatalogGate, Cli, FlankDiscovery};
use crate::flank;
use crate::genotype::{self, GenotypeOpts};
use crate::inputs;
use crate::kernel::GenericBank;
use crate::measure::{self, MeasureParams};
use crate::model::{LocusCall, LocusMeasurement};
use crate::primer_cluster;
use crate::ref_align::RefAlignConfig;
use crate::reference;
use crate::reference_aligned::{build_reference_aligned_cores, measure_locus_reference_aligned};
use crate::residual::{self, ResidualExplanation};
use crate::ssr;
use crate::template::{self, TemplateParams};

struct LocusTask {
    barcode: String,
    primer: String,
    path: PathBuf,
}

/// Runs the full pipeline: amplicut -> template -> SSR hits -> measurement ->
/// genotyping -> `<out_dir>/calls.tsv`.
pub fn run(cli: &Cli) -> Result<()> {
    cli.validate()?;

    let barcodes = inputs::collect_barcode_fastqs(&cli.inputs)?;
    if barcodes.is_empty() {
        bail!("no .fastq inputs found");
    }
    let loaded_primers = inputs::load_primer_names(&cli.primers)?;

    prepare_out_dir(cli)?;

    if cli.primer_cluster_filter {
        primer_cluster::validate_output_dir(&cli.resolved_primer_cluster_output_dir(), cli.force)?;
    }

    let amp = amplicut_stage::run_amplicut(&cli.primers, &barcodes, &cli.out_dir)
        .context("amplicut stage failed")?;
    if amp.primers != loaded_primers {
        bail!(
            "primer names changed between loading ({:?}) and amplicut ({:?})",
            loaded_primers,
            amp.primers
        );
    }
    let primers = amp.primers;

    let locus_dir = if cli.primer_cluster_filter {
        let cluster_dir = cli.resolved_primer_cluster_output_dir();
        let params = cli.primer_cluster_params();
        let run_label = cli.resolved_run_id();
        let pc = primer_cluster::run(
            &cli.primers,
            &amp.dir,
            &barcodes,
            &primers,
            &cluster_dir,
            &run_label,
            &params,
            cli.force,
        )
        .context("primer-cluster stage failed")?;
        log::info!(
            "primer-cluster stage done: total={} main={} candidate={} offtarget={} noise={} review={}",
            pc.total_reads,
            pc.main_reads,
            pc.candidate_reads,
            pc.offtarget_reads,
            pc.noise_reads,
            pc.review_reads
        );
        pc.filtered_dir
    } else {
        amp.dir.clone()
    };

    let mut tasks = Vec::with_capacity(barcodes.len() * primers.len());
    for bc in &barcodes {
        for primer in &primers {
            tasks.push(LocusTask {
                barcode: bc.barcode.clone(),
                primer: primer.clone(),
                path: locus_fastq(&locus_dir, &bc.barcode, primer),
            });
        }
    }
    log::info!(
        "measuring {} locus(ies) ({} barcode(s) x {} primer(s))",
        tasks.len(),
        barcodes.len(),
        primers.len()
    );

    let template_params = TemplateParams::default();
    let measure_params = MeasureParams {
        repeat_normalize: cli.repeat_normalize,
        merge_gap: cli.hit_merge_gap,
        split_ssr_regions: cli.split_ssr_regions,
        disjoint_ssr_regions: cli.disjoint_ssr_regions,
        ..MeasureParams::default()
    };

    let primer_pairs = if matches!(cli.flank_discovery, FlankDiscovery::ProdCatalogV1) {
        Some(allele_catalog::load_primer_pairs(&cli.primers)?)
    } else {
        None
    };
    let catalog_cfg = CatalogConfig {
        measure_mode: cli.catalog_measure_mode,
        primer_mode: cli.catalog_primer_mode,
        hit_merge_gap: cli.hit_merge_gap,
        ..CatalogConfig::default()
    };

    let reference_map = match cli.flank_discovery {
        FlankDiscovery::ReferenceAnchored | FlankDiscovery::ReferenceAligned => {
            let path = match cli.reference_fasta.as_deref() {
                Some(p) => p,
                None => match cli.flank_discovery {
                    FlankDiscovery::ReferenceAnchored => {
                        bail!("reference_anchored flank discovery requires --reference-fasta")
                    }
                    FlankDiscovery::ReferenceAligned => {
                        bail!("reference_aligned flank discovery requires --reference-fasta")
                    }
                    _ => unreachable!("reference_map only loads for reference strategies"),
                },
            };
            Some(reference::load_reference_fasta(path)?)
        }
        _ => None,
    };

    let results: Vec<(
        LocusMeasurement,
        Vec<flank::FlankRow>,
        Option<CatalogDiagnostics>,
        Vec<ResidualExplanation>,
    )> = tasks
        .par_iter()
        .map(|task| match cli.flank_discovery {
            FlankDiscovery::TemplateSsr => {
                measure_task_template_ssr(task, &template_params, &measure_params)
                    .map(|(m, f)| (m, f, None, Vec::new()))
            }
            FlankDiscovery::ClusterConsensus => {
                measure_task_cluster_consensus(task, &measure_params)
                    .map(|(m, f)| (m, f, None, Vec::new()))
            }
            FlankDiscovery::ProdCatalogV1 => measure_task_prod_catalog_v1(
                task,
                &measure_params,
                primer_pairs.as_ref(),
                &catalog_cfg,
                cli.catalog_gate,
                cli.catalog_branch_flanks,
            )
            .map(|(m, f, d)| (m, f, d, Vec::new())),
            FlankDiscovery::ReferenceAnchored => measure_task_reference_anchored(
                task,
                &measure_params,
                reference_map.as_ref(),
                cli.residual_explain,
            )
            .map(|(m, f, exps)| (m, f, None, exps)),
            FlankDiscovery::ReferenceAligned => measure_task_reference_aligned(
                task,
                &measure_params,
                reference_map.as_ref(),
                cli.residual_explain,
            )
            .map(|(m, f, exps)| (m, f, None, exps)),
        })
        .collect::<Result<Vec<_>>>()?;
    let mut flanks: Vec<flank::FlankRow> = Vec::new();
    let mut measurements: Vec<LocusMeasurement> = Vec::with_capacity(results.len());
    let mut catalog_diags: Vec<CatalogDiagnostics> = Vec::new();
    let mut residual_explanations: Vec<ResidualExplanation> = Vec::new();
    for (m, mut f, d, exps) in results {
        measurements.push(m);
        flanks.append(&mut f);
        if let Some(d) = d {
            catalog_diags.push(d);
        }
        residual_explanations.extend(exps);
    }

    log::info!("calling genotypes");
    let reference_mode = matches!(
        cli.flank_discovery,
        FlankDiscovery::ReferenceAnchored | FlankDiscovery::ReferenceAligned
    );
    let opts = GenotypeOpts {
        modal_guard: cli.modal_guard,
        modal_margin_per_read: cli.modal_margin_per_read,
        het_mode_guard: cli.het_refine,
        broad_allele_center: cli.broad_allele_center,
        broad_allele_center_min_span_units: cli.broad_allele_center_min_span_units,
        adj_minor_longer: if cli.het_refine { 0.25 } else { 0.40 },
        dlln_adj: Some(if cli.het_refine { 0.39 } else { 0.40 }),
        region_min_support_frac: if reference_mode { 0.05 } else { 0.0 },
        region_min_support_reads: if reference_mode { 5 } else { 0 },
        ..GenotypeOpts::default()
    };
    let calls: Vec<LocusCall> = measurements
        .par_iter()
        .map_init(GenericBank::embedded, |bank, rec| {
            genotype::genotype_locus(rec, bank, &opts)
        })
        .collect();

    let calls_path = cli.out_dir.join("calls.tsv");
    genotype::write_calls_tsv(&calls_path, &calls, &measurements)?;
    log::info!("wrote {} -> {}", calls.len(), calls_path.display());
    let flanks_path = cli.out_dir.join("flanks.tsv");
    flank::write_flanks_tsv(&flanks_path, &flanks)?;
    log::info!(
        "wrote {} flank rows -> {}",
        flanks.len(),
        flanks_path.display()
    );
    if let Some(diag_path) = &cli.diagnostics {
        write_diagnostics(diag_path, &measurements)?;
        log::info!(
            "wrote {} diagnostics -> {}",
            measurements.len(),
            diag_path.display()
        );
    }
    if let Some(cat_diag_path) = &cli.catalog_diagnostics {
        if matches!(cli.flank_discovery, FlankDiscovery::ProdCatalogV1) {
            allele_catalog::write_catalog_diagnostics(cat_diag_path, &catalog_diags)?;
            log::info!(
                "wrote {} catalog diagnostics -> {}",
                catalog_diags.len(),
                cat_diag_path.display()
            );
        }
    }
    if cli.residual_explain {
        let exp_path = cli.out_dir.join("residual_explanations.tsv");
        write_residual_explanations(&exp_path, &residual_explanations)?;
        log::info!(
            "wrote {} residual explanations -> {}",
            residual_explanations.len(),
            exp_path.display()
        );
    }
    Ok(())
}

fn fmt_count_map(m: &BTreeMap<i32, u64>) -> String {
    m.iter()
        .map(|(k, v)| format!("{k}:{v}"))
        .collect::<Vec<_>>()
        .join(",")
}

fn write_residual_explanations(path: &Path, rows: &[ResidualExplanation]) -> Result<()> {
    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "barcode\tprimer\tregion_idx\tunit\tspan\tmotifs\tcandidate_kind\tcandidate_start\tcandidate_end\tcandidate_motif\tcandidate_ref_len\tjoint_reads\tagree_frac\toff_agree_frac\tzero_agree_frac\traw_counts\tresolved_counts"
    )?;
    let mut sorted: Vec<&ResidualExplanation> = rows.iter().collect();
    sorted.sort_by(|a, b| {
        (a.barcode.as_str(), a.primer.as_str(), a.region_idx).cmp(&(
            b.barcode.as_str(),
            b.primer.as_str(),
            b.region_idx,
        ))
    });
    for e in sorted {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}",
            e.barcode,
            e.primer,
            e.region_idx,
            e.unit,
            e.span,
            e.motifs,
            e.candidate_kind,
            e.candidate_start,
            e.candidate_end,
            e.candidate_motif,
            e.candidate_ref_len,
            e.joint_reads,
            e.agree_frac,
            e.off_agree_frac,
            e.zero_agree_frac,
            fmt_count_map(&e.raw_counts),
            fmt_count_map(&e.resolved_counts)
        )?;
    }
    w.flush()
        .with_context(|| format!("flush {}", path.display()))
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

fn write_u64_map<W: Write>(w: &mut W, m: &BTreeMap<usize, u64>) -> std::io::Result<()> {
    write!(w, "{{")?;
    for (i, (k, v)) in m.iter().enumerate() {
        if i > 0 {
            write!(w, ",")?;
        }
        write!(w, "\"{k}\":{v}")?;
    }
    write!(w, "}}")
}

fn write_i32_map<W: Write>(w: &mut W, m: &BTreeMap<i32, u64>) -> std::io::Result<()> {
    write!(w, "{{")?;
    for (i, (k, v)) in m.iter().enumerate() {
        if i > 0 {
            write!(w, ",")?;
        }
        write!(w, "\"{k}\":{v}")?;
    }
    write!(w, "}}")
}

fn write_vec_counts<W: Write>(w: &mut W, m: &BTreeMap<Vec<i32>, u64>) -> std::io::Result<()> {
    write!(w, "{{")?;
    for (i, (k, v)) in m.iter().enumerate() {
        if i > 0 {
            write!(w, ",")?;
        }
        let key = k
            .iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(",");
        write!(w, "\"{key}\":{v}")?;
    }
    write!(w, "}}")
}

fn write_diagnostics(path: &Path, measurements: &[LocusMeasurement]) -> Result<()> {
    let file = File::create(path).with_context(|| format!("create {}", path.display()))?;
    let mut w = BufWriter::new(file);
    let mut sorted: Vec<&LocusMeasurement> = measurements.iter().collect();
    sorted.sort_by(|a, b| {
        (a.barcode.as_str(), a.primer.as_str()).cmp(&(b.barcode.as_str(), b.primer.as_str()))
    });
    for m in sorted {
        write!(
            w,
            "{{\"barcode\":\"{}\",\"primer\":\"{}\",\"n_reads\":{},\"template_len\":{},\"raw_len_counts\":",
            json_escape(&m.barcode),
            json_escape(&m.primer),
            m.n_reads,
            m.template_len
        )?;
        write_u64_map(&mut w, &m.raw_len_counts)?;
        write!(w, ",\"regions\":[")?;
        for (i, rg) in m.regions.iter().enumerate() {
            if i > 0 {
                write!(w, ",")?;
            }
            write!(
                w,
                "{{\"idx\":{},\"start\":{},\"end\":{},\"span\":{},\"motifs\":\"{}\",\"unit\":{},\"k_left\":{},\"k_right\":{},\"n_missing\":{},\"counts_adj\":",
                rg.spec.idx,
                rg.spec.start,
                rg.spec.end,
                rg.spec.span,
                json_escape(&rg.spec.motifs),
                rg.spec.unit,
                rg.k_left,
                rg.k_right,
                rg.n_missing
            )?;
            write_i32_map(&mut w, &rg.counts_adj)?;
            write!(w, ",\"counts_ext\":")?;
            write_i32_map(&mut w, &rg.counts_ext)?;
            write!(w, ",\"counts_raw\":")?;
            write_i32_map(&mut w, &rg.counts_raw)?;
            write!(w, ",\"counts\":")?;
            write_i32_map(&mut w, &rg.counts)?;
            write!(w, "}}")?;
        }
        write!(w, "],\"vec_counts\":")?;
        write_vec_counts(&mut w, &m.vec_counts)?;
        writeln!(w, "}}")?;
    }
    w.flush()
        .with_context(|| format!("flush {}", path.display()))?;
    Ok(())
}

fn prepare_out_dir(cli: &Cli) -> Result<()> {
    if cli.out_dir.exists() {
        if cli.force {
            let amp_dir = cli.out_dir.join("amplicut");
            if amp_dir.is_dir() {
                fs::remove_dir_all(&amp_dir).with_context(|| {
                    format!("cannot remove previous output {}", amp_dir.display())
                })?;
            } else if amp_dir.exists() {
                fs::remove_file(&amp_dir)
                    .with_context(|| format!("cannot remove {}", amp_dir.display()))?;
            }
            let calls = cli.out_dir.join("calls.tsv");
            if calls.exists() {
                fs::remove_file(&calls)
                    .with_context(|| format!("cannot remove {}", calls.display()))?;
            }
            let flanks = cli.out_dir.join("flanks.tsv");
            if flanks.exists() {
                fs::remove_file(&flanks)
                    .with_context(|| format!("cannot remove {}", flanks.display()))?;
            }
            let residual = cli.out_dir.join("residual_explanations.tsv");
            if residual.exists() {
                fs::remove_file(&residual)
                    .with_context(|| format!("cannot remove {}", residual.display()))?;
            }
        }
    } else {
        fs::create_dir_all(&cli.out_dir)
            .with_context(|| format!("cannot create output directory {}", cli.out_dir.display()))?;
    }
    Ok(())
}

fn measure_task_template_ssr(
    task: &LocusTask,
    template_params: &TemplateParams,
    measure_params: &MeasureParams,
) -> Result<(LocusMeasurement, Vec<flank::FlankRow>)> {
    let ctx = || format!("locus barcode={} primer={}", task.barcode, task.primer);
    let seqs = inputs::read_fastq_seqs(&task.path).with_context(ctx)?;
    let picked = template::pick_template(&seqs, template_params);
    let (template, hits) = match picked {
        Some(tmpl) => {
            let hits = ssr::find_ssr_hits(&tmpl).with_context(ctx)?;
            (Some(tmpl), hits)
        }
        None => (None, Vec::new()),
    };
    let mut rec = measure::measure_locus(&seqs, template.as_deref(), &hits, measure_params);
    rec.barcode = task.barcode.clone();
    rec.primer = task.primer.clone();
    let rows = match template.as_deref() {
        Some(tmpl) => {
            flank::template_ssr_flanks_from_measurement(&task.barcode, &task.primer, tmpl, &rec)
        }
        None => Vec::new(),
    };
    Ok((rec, rows))
}

fn measure_task_reference_anchored(
    task: &LocusTask,
    measure_params: &MeasureParams,
    reference_map: Option<&HashMap<String, String>>,
    residual_explain: bool,
) -> Result<(
    LocusMeasurement,
    Vec<flank::FlankRow>,
    Vec<ResidualExplanation>,
)> {
    let ctx = || format!("locus barcode={} primer={}", task.barcode, task.primer);
    let seqs = inputs::read_fastq_seqs(&task.path).with_context(ctx)?;

    // Look up the reference sequence for this task's primer.
    let ref_seq = reference_map
        .and_then(|m| m.get(&task.primer))
        .with_context(|| {
            format!(
                "{}: no reference sequence found for primer '{}'",
                ctx(),
                task.primer
            )
        })?;

    // Discover raw SSR hits on the reference sequence, then resolve
    // overlapping/rotated hits into a canonical non-overlapping tiling.
    let raw_hits = ssr::find_ssr_hits_raw_v09(ref_seq).with_context(ctx)?;
    let hits = measure::resolve_nonoverlapping_hits(&raw_hits);

    // Perform anchored measurement using the reference as template.
    let mut rec = measure::measure_locus_resolved(&seqs, Some(ref_seq), &hits, measure_params);
    rec.barcode = task.barcode.clone();
    rec.primer = task.primer.clone();

    let explanations = if residual_explain {
        residual::explain_measurement(&mut rec, &seqs, ref_seq, &raw_hits)
    } else {
        Vec::new()
    };

    // Generate FlankRows from the measurement, setting flank_source to "reference".
    let mut rows = Vec::new();
    for rg in &rec.regions {
        let st = rg.spec.start;
        let en = rg.spec.end;
        if !(st < en && en <= ref_seq.len()) {
            continue;
        }
        let lstart = st.saturating_sub(25);
        let rend = (en + 25).min(ref_seq.len());
        let left = ref_seq.get(lstart..st).unwrap_or("");
        let right = ref_seq.get(en..rend).unwrap_or("");
        if left.len() < 8 || right.len() < 8 {
            continue;
        }
        let mut row = flank::FlankRow::blank(&task.barcode, &task.primer);
        row.region_id = format!("{}_l{}", task.primer, rg.spec.idx);
        row.left_flank = left.to_string();
        row.right_flank = right.to_string();
        row.span = rg.spec.span.to_string();
        row.unit = rg.spec.unit.to_string();
        row.motif = rg.spec.motifs.clone();
        row.n_reads = rec.n_reads.to_string();
        row.flank_source = "reference".to_string();
        rows.push(row);
    }

    Ok((rec, rows, explanations))
}

fn measure_task_reference_aligned(
    task: &LocusTask,
    measure_params: &MeasureParams,
    reference_map: Option<&HashMap<String, String>>,
    residual_explain: bool,
) -> Result<(
    LocusMeasurement,
    Vec<flank::FlankRow>,
    Vec<ResidualExplanation>,
)> {
    let ctx = || format!("locus barcode={} primer={}", task.barcode, task.primer);
    let seqs = inputs::read_fastq_seqs(&task.path).with_context(ctx)?;

    // Look up the reference sequence for this task's primer.
    let ref_seq = reference_map
        .and_then(|m| m.get(&task.primer))
        .with_context(|| {
            format!(
                "{}: no reference sequence found for primer '{}'",
                ctx(),
                task.primer
            )
        })?;

    let raw_hits = ssr::find_ssr_hits_raw_v09(ref_seq).with_context(ctx)?;
    let align_cfg = RefAlignConfig::default();

    // Build read-to-reference alignment core specs (used for flank rows) and
    // measure the locus with the reference-aligned backend.
    let cores = build_reference_aligned_cores(ref_seq, &raw_hits, measure_params);
    let mut rec = measure_locus_reference_aligned(
        &seqs,
        Some(ref_seq),
        &raw_hits,
        measure_params,
        &align_cfg,
    );
    rec.barcode = task.barcode.clone();
    rec.primer = task.primer.clone();

    // TODO(integration): wire new-strategy residual explanations once the
    // reference_aligned residual API is available. For now explanations stay
    // empty while `--residual-explain true` still writes the (header-only)
    // residual_explanations.tsv. The old reference_anchored residual path
    // above is intentionally untouched.
    let _ = residual_explain;
    let explanations: Vec<ResidualExplanation> = Vec::new();

    // Generate FlankRows from the reference-aligned cores, setting
    // flank_source to "reference" (same layout as reference_anchored).
    let mut rows = Vec::new();
    for spec in &cores {
        let st = spec.start;
        let en = spec.end;
        if !(st < en && en <= ref_seq.len()) {
            continue;
        }
        let lstart = st.saturating_sub(25);
        let rend = (en + 25).min(ref_seq.len());
        let left = ref_seq.get(lstart..st).unwrap_or("");
        let right = ref_seq.get(en..rend).unwrap_or("");
        if left.len() < 8 || right.len() < 8 {
            continue;
        }
        let mut row = flank::FlankRow::blank(&task.barcode, &task.primer);
        row.region_id = format!("{}_l{}", task.primer, spec.idx);
        row.left_flank = left.to_string();
        row.right_flank = right.to_string();
        row.span = spec.span.to_string();
        row.unit = spec.unit.to_string();
        row.motif = spec.motifs.clone();
        row.n_reads = rec.n_reads.to_string();
        row.flank_source = "reference".to_string();
        rows.push(row);
    }

    Ok((rec, rows, explanations))
}

fn measure_task_cluster_consensus(
    task: &LocusTask,
    measure_params: &MeasureParams,
) -> Result<(LocusMeasurement, Vec<flank::FlankRow>)> {
    let ctx = || format!("locus barcode={} primer={}", task.barcode, task.primer);
    let seqs = inputs::read_fastq_seqs(&task.path).with_context(ctx)?;
    flank::discover_cluster_consensus(&seqs, &task.barcode, &task.primer, measure_params)
        .with_context(ctx)
}

fn measure_task_prod_catalog_v1(
    task: &LocusTask,
    measure_params: &MeasureParams,
    primer_pairs: Option<&std::collections::HashMap<String, allele_catalog::PrimerPair>>,
    catalog_cfg: &CatalogConfig,
    gate: CatalogGate,
    branch_flanks: bool,
) -> Result<(
    LocusMeasurement,
    Vec<flank::FlankRow>,
    Option<CatalogDiagnostics>,
)> {
    let ctx = || format!("locus barcode={} primer={}", task.barcode, task.primer);
    let seqs = inputs::read_fastq_seqs(&task.path).with_context(ctx)?;
    let pair = primer_pairs.and_then(|m| m.get(&task.primer));
    let result = allele_catalog::discover_prod_catalog_v1(
        &seqs,
        &task.barcode,
        &task.primer,
        pair,
        catalog_cfg,
        branch_flanks,
    );
    let allele_catalog::CatalogAmpliconResult {
        measurement,
        flanks,
        mut diag,
        n_loci,
        min_lcs_len,
        min_lcp_len,
        any_boundary_specific,
        any_low_public_flank,
        any_compound_instability,
    } = result;
    let gate_label = match gate {
        CatalogGate::Off => "off",
        CatalogGate::Hybrid => "hybrid",
        CatalogGate::Shadow => "shadow",
    };
    diag.gate = gate_label.to_string();
    match gate {
        CatalogGate::Off => {
            diag.chosen = "catalog".to_string();
            diag.gate_reason = "gate_off".to_string();
            Ok((measurement, flanks, Some(diag)))
        }
        CatalogGate::Shadow => {
            let (meas_b, flanks_b) = flank::discover_cluster_consensus(
                &seqs,
                &task.barcode,
                &task.primer,
                measure_params,
            )
            .with_context(ctx)?;
            diag.chosen = "cluster_consensus".to_string();
            diag.gate_reason = "shadow".to_string();
            Ok((meas_b, flanks_b, Some(diag)))
        }
        CatalogGate::Hybrid => {
            let _ = (min_lcs_len, min_lcp_len);
            let structural_defect = n_loci >= 3 && (any_low_public_flank || any_boundary_specific);
            let threshold_met = structural_defect && !any_compound_instability;
            let reason = if n_loci < 3 {
                "n_loci_lt_3"
            } else if any_compound_instability {
                "compound_1bp_guard"
            } else if any_boundary_specific {
                "boundary_allele_specific"
            } else if any_low_public_flank {
                "low_public_flank"
            } else {
                "gate_false"
            };
            if threshold_met && !measurement.regions.is_empty() {
                diag.chosen = "catalog".to_string();
                diag.gate_reason = reason.to_string();
                Ok((measurement, flanks, Some(diag)))
            } else {
                let (meas_b, flanks_b) = flank::discover_cluster_consensus(
                    &seqs,
                    &task.barcode,
                    &task.primer,
                    measure_params,
                )
                .with_context(ctx)?;
                diag.chosen = "cluster_consensus".to_string();
                diag.gate_reason = if threshold_met {
                    "catalog_empty".to_string()
                } else {
                    reason.to_string()
                };
                Ok((meas_b, flanks_b, Some(diag)))
            }
        }
    }
}
