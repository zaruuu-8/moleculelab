/**
 * Types mirroring the Python bundle contracts.
 *
 * These are written by hand against the real output of scripts/bundle.py.
 * If a field is optional here, it is because the pipeline can genuinely omit
 * it (e.g. a novelty bin with too few compounds to report an error), not
 * because of uncertainty about the schema.
 */

export interface Histogram {
  counts: number[];
  bin_edges: number[];
  n: number;
}

export interface Metrics {
  n: number;
  mae: number;
  rmse: number;
  /** Null when undefined, e.g. R2 of a degenerate sample. */
  r2: number | null;
  /**
   * Null when a correlation is undefined — the median dummy predicts a
   * constant, so it has no ranking ability at all. The pipeline serialises
   * that as null rather than NaN, because bare NaN is not valid JSON.
   */
  spearman: number | null;
  spearman_p: number | null;
  pearson: number | null;
  bias: number;
  median_abs_error: number;
}

export interface BaselineComparison {
  baseline_mae: number;
  model_mae: number;
  mae_reduction_log_units: number;
  mae_relative_reduction: number | null;
  beats_baseline: boolean;
  interpretation: string;
}

export interface NoveltyBinError {
  bin_low: number;
  bin_high: number;
  label: string;
  n: number;
  mae?: number;
  rmse?: number;
  bias?: number;
  mean_measured_pic50?: number;
  note?: string;
}

export interface BootstrapInterval {
  available: boolean;
  reason?: string;
  method?: string;
  n_groups: number;
  n_resamples?: number;
  confidence_level?: number;
  mae?: { low: number; high: number };
  rmse?: { low: number; high: number };
  r2?: { low: number; high: number };
  note?: string;
}

export interface ResidualSummary {
  mean: number;
  std: number | null;
  skew: number | null;
  percentiles: Record<string, number>;
  "fraction_within_0.5_log": number;
  "fraction_within_1.0_log": number;
  histogram: { counts: number[]; bin_edges: number[] };
}

export interface SplitResult {
  model: Metrics;
  dummy_median: Metrics;
  vs_baseline: BaselineComparison;
  residuals: ResidualSummary;
  errors_by_novelty?: NoveltyBinError[];
  bootstrap?: BootstrapInterval;
}

export interface ConformalCoverageRow {
  label: string;
  bin_low: number;
  bin_high: number;
  n: number;
  empirical_coverage?: number;
  mean_interval_width?: number;
  meets_nominal?: boolean;
  note?: string;
}

export interface Conformal {
  alpha: number;
  half_width: number;
  n_calibration: number;
  nominal_coverage: number;
  empirical_coverage_overall: number | null;
  coverage_by_bin: ConformalCoverageRow[];
  assumption: string;
}

export interface LeakageContrast {
  random_split_test: Metrics;
  scaffold_split_test: Metrics;
  r2_optimism: number;
  mae_optimism_log_units: number;
  interpretation: string;
}

export interface SimilarityProfile {
  n: number;
  mean_max_tanimoto: number;
  median_max_tanimoto: number;
  p10_max_tanimoto: number;
  p90_max_tanimoto: number;
  "fraction_above_0.85": number;
  "fraction_below_0.40": number;
}

/* ---------- manifest.json ---------- */

export interface Manifest {
  schema_version: string;
  generated_utc: string;
  training_run_id: string;
  curation_run_id: string;
  source: {
    database: string;
    release: string;
    release_date: string;
    api_root: string;
    retrieved_utc: string;
    license: string;
    citation: string;
    snapshot_digests: { assays_sha256: string; activities_sha256: string };
  };
  target: {
    target_chembl_id: string;
    pref_name: string;
    target_type: string;
    organism: string;
    accessions: string[];
    identity_checks: Record<string, boolean>;
  };
  endpoint: {
    standard_type: string;
    units: string;
    label: string;
    direction: string;
    assay_requirements: Record<string, string | number | boolean>;
  };
  config: Record<string, unknown>;
  tool_versions: Record<string, string>;
  git_commit: string | null;
  feature_spec: Record<string, unknown>;
  dataset_size: {
    activity_records_downloaded: number;
    assays_downloaded: number;
    measurements_curated: number;
    distinct_structures: number;
    compounds_in_dataset: number;
    compounds_excluded_discordant: number;
    distinct_scaffolds: number;
  };
  headline: {
    selected_model: string;
    selected_params: Record<string, unknown>;
    test_n: number;
    test_mae_log_units: number;
    test_rmse_log_units: number;
    test_r2: number;
    test_spearman: number;
    baseline_mae_log_units: number;
    primary_limitation: string;
  };
  artifact_digests: Record<string, string>;
  disclaimer: string;
}

/* ---------- pipeline.json ---------- */

export interface PipelineNode {
  id: string;
  label: string;
  stage: string;
  status: string;
  primary_count: number;
  primary_unit: string;
  secondary: { label: string; value: string | number }[];
  parameters: Record<string, string | number | boolean>;
  explanation: string;
  evidence: string;
  detail_view: string;
}

export interface PipelineEdge {
  from: string;
  to: string;
  label: string;
}

export interface Pipeline {
  schema_version: string;
  run_id: string;
  nodes: PipelineNode[];
  edges: PipelineEdge[];
  note: string;
}

/* ---------- dataset.json ---------- */

export interface FunnelStep {
  step: number;
  label: string;
  kept: number;
  dropped: number;
  reason: string;
  detail: Record<string, number>;
}

export interface GalleryMolecule {
  molecule_chembl_id: string;
  standardized_smiles: string;
  pic50: number;
  ic50_nm: number;
  n_measurements: number;
  split: string;
  scaffold: string;
  svg: string;
  chembl_url: string;
}

export interface RecordRow {
  molecule_chembl_id: string;
  standardized_smiles: string;
  inchikey: string;
  pic50: number;
  ic50_nm: number;
  n_measurements: number;
  pic50_range: number;
  split: string;
  scaffold: string;
  mol_weight: number;
  logp_crippen: number;
  tpsa: number;
  assay_count: number;
  document_count: number;
  earliest_document_year: number | null;
  chembl_url: string;
}

export interface ScaffoldRow {
  scaffold: string;
  n_compounds: number;
  svg: string;
  splits: string[];
}

export interface Dataset {
  schema_version: string;
  run_id: string;
  source: { release: string; release_date: string; retrieved_utc: string };
  exclusion_funnel: FunnelStep[];
  assay_eligibility: {
    assays_total: number;
    assays_eligible: number;
    rejection_counts: Record<string, number>;
  };
  pchembl_crosscheck: {
    records_compared: number;
    max_abs_difference: number;
    tolerance: number;
    within_tolerance: boolean;
  };
  counts: Record<string, number>;
  pic50_distribution: Histogram;
  pic50_summary: {
    n: number;
    mean: number;
    median: number;
    sd: number;
    min: number;
    max: number;
    p25: number;
    p75: number;
  };
  pic50_by_split: Record<string, Histogram>;
  replicate_range_distribution: Histogram | null;
  replicate_summary: {
    n_with_replicates: number;
    median_range_log_units: number | null;
    p90_range_log_units: number | null;
    discordance_threshold: number;
  };
  publication_years: { histogram: Histogram | null; min: number | null; max: number | null };
  scaffold_table: ScaffoldRow[];
  scaffold_size_distribution: {
    singletons: number;
    two_to_nine: number;
    ten_or_more: number;
    largest_group_size: number;
  };
  molecule_gallery: GalleryMolecule[];
  record_table: RecordRow[];
  record_table_note: string;
}

/* ---------- models.json ---------- */

export interface CVResultRow {
  model: string;
  params: Record<string, unknown>;
  mean_mae: number;
  std_mae: number;
  mean_rmse: number;
  mean_r2: number;
  fold_mae: number[];
  n_folds: number;
}

export interface ModelsBundle {
  schema_version: string;
  run_id: string;
  selected_model: string;
  selected_params: Record<string, unknown>;
  selection: {
    metric: string;
    n_folds: number;
    n_configurations: number;
    best_per_model: Record<string, CVResultRow>;
    all_results: CVResultRow[];
    note: string;
  };
  results: Record<string, SplitResult>;
  conformal: Conformal;
  leakage_contrast: LeakageContrast;
  split_chemical_distance: Record<string, SimilarityProfile>;
  split_label_distribution: Record<
    string,
    { n: number; pic50_mean: number; pic50_sd: number; pic50_min: number; pic50_max: number }
  >;
  model_descriptions: Record<string, string>;
}

/* ---------- predictions.json ---------- */

export interface PredictionRow {
  split: string;
  molecule_chembl_id: string;
  measured_pic50: number;
  predicted_pic50: number;
  baseline_pic50: number;
  residual: number;
  max_tanimoto_to_train: number | null;
  novelty_bin: string;
  scaffold: string;
  n_measurements: number;
}

export interface PredictionsBundle {
  schema_version: string;
  run_id: string;
  predictions: PredictionRow[];
  note: string;
  axis_labels: { x: string; y: string };
}

/* ---------- examples.json ---------- */

export interface ExampleMolecule {
  molecule_chembl_id: string;
  smiles: string;
  split: string;
  split_label: string;
  measured_pic50: number;
  measured_ic50_nm: number;
  n_measurements: number;
  scaffold: string;
  svg: string;
  chembl_url: string;
}

export interface ExamplesBundle {
  schema_version: string;
  examples: ExampleMolecule[];
  note: string;
  bounds: {
    max_smiles_length: number;
    max_heavy_atoms: number;
    allowed_elements: string[];
  };
}

/* ---------- live API ---------- */

export interface NearestAnalog {
  standardized_smiles: string;
  molecule_chembl_id: string;
  tanimoto: number;
  measured_pic50: number;
  measured_ic50_nm: number;
  n_measurements: number;
  chembl_url: string;
}

export interface DomainAssessment {
  max_tanimoto: number;
  novelty_bin: string;
  in_domain: boolean;
  is_near_duplicate: boolean;
  nearest_analogs: NearestAnalog[];
  warnings: string[];
  historical_mae_in_bin: number | null;
  bin_sample_size: number | null;
}

export interface PredictResponse {
  run_id: string;
  model_name: string;
  input_smiles: string;
  standardized_smiles: string;
  inchikey: string;
  standardization: {
    salt_or_counterion_removed: boolean;
    charge_neutralised: boolean;
    has_stereocentres: boolean;
    note: string;
  };
  prediction: {
    pic50: number;
    indicative_ic50_nm: number;
    units: string;
    interval_low_pic50: number;
    interval_high_pic50: number;
    interval_nominal_coverage: number;
    interval_note: string;
    interval_measured_coverage_in_this_band: number | null;
    training_hit_note?: string;
  };
  applicability_domain: DomainAssessment;
  is_exact_training_compound: boolean;
  descriptors: Record<string, number>;
  descriptor_units: Record<string, string>;
  fingerprint: {
    n_bits_set: number;
    n_bits_total: number;
    on_bits: number[];
    example_environments: {
      bit: number;
      n_occurrences: number;
      centre_atom_index: number;
      centre_atom_symbol: string;
      centre_is_aromatic: boolean;
      radius: number;
    }[];
    note: string;
  };
  svg: string;
  disclaimer: string;
  elapsed_ms: number;
  cached: boolean;
}

export interface ApiError {
  error: string;
  detail: string;
  kind: string;
  allowed_elements?: string[];
  max_heavy_atoms?: number;
}

export interface HealthResponse {
  status: string;
  detail?: string;
  run_id: string | null;
  model_name?: string;
  model_params?: Record<string, unknown>;
  n_training_reference?: number;
  conformal?: {
    half_width_log_units: number;
    nominal_coverage: number;
    empirical_coverage_overall: number | null;
    assumption: string;
  };
  bounds?: Record<string, number>;
}

export interface BundleSet {
  manifest: Manifest;
  pipeline: Pipeline;
  dataset: Dataset;
  models: ModelsBundle;
  predictions: PredictionsBundle;
  examples: ExamplesBundle;
}
