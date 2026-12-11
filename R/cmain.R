#' Count alleles
#'
#' @param sample A camdac sample object
#' @param config A camac allele object
#' @export
cmain_count_alleles <- function(sample, config) {

  # Skip if no BAM file provided
  if (is.null(sample$bam)) {
    logging::logdebug("No BAM. Skipping allele counting for %s", paste0(sample$patient_id, ":", sample$id), logger="CAMDAC")
    return(NULL)
  }

  # Error if BAM file does not exist
  if (!file.exists(sample$bam)){
    logging::logerror("BAM file does not exist for: %s:%s", sample$patient_id, sample$id, logger="CAMDAC")
    stop()
  }

  #  Check if outputs exist and skip if required
  output_filename <- get_fpath(sample, config, "counts")
  if (file.exists(output_filename) && !config$overwrite) {
    logging::loginfo("Object already exists, skipping allele counting for %s", paste0(sample$patient_id, ":", sample$id), logger="CAMDAC")
    return(output_filename)
  }

  # Create temporary directory for allele counts files
  tempdir <- tempfile(
    pattern = "counts",
    tmpdir = fs::path_dir(output_filename)
  )
  fs::dir_create(tempdir)

  # Load BAM regions to analyse (segments) as a list of GRanges
  if (is.null(config$regions)) {
    # Create segments across entire reference genome
    # The number of sections per chromosome is given by the config n_seg_split option.
    segments_rds <- get_reference_files(config, type = "segments_files")
    segments <- split_segments_gr(segments_rds, config$n_seg_split)
  } else {
    # Read segments BED file as a list of granges
    segments <- read_segments_bed(config$regions)
  }
  # Load SNP and CpG loci for reference genome
  loci_files <- get_reference_files(config, type = "loci_files")

  # Load sample data
  bam_file <- sample$bam
  paired_end <- is_pe(config)
  drop_ccgg <- is_ccgg(config)
  min_mapq <- config$min_mapq
  min_cov <- config$min_cov

  # Prepare the loci list (Master process reads disk 24 times)
  loci_list <- prepare_loci_list(segments, loci_files, drop_ccgg)
  
  logging::loginfo("Counting alleles for %s", paste0(sample$patient_id, ":", sample$id), logger="CAMDAC")
  # For each segment, load the pre-keyed loci file segment and call allele counter in parallel
  # Segments list is forked from the shared memory
  #   Set warn=2 to ensure foreach fails if any of the parallel workers are terminated or raise a warning.
  #   without this option, foreach simply returns a warning and the pipeline continues. Essential for memory warning terminations.
  options(warn = 2)
  tmpfiles <- foreach(i = seq_along(segments), .combine = "c") %dopar% {
    # Worker-specific variables
    seg <- segments[[i]]
    l_dt <- loci_list[[i]]

    # Check if there are actually any loci to count in this segment
    if (is.logical(l_dt) && is.na(l_dt)) {
       return(NULL) # Skip this segment entirely
    }
     
    # Force fst and data.table to use a single thread inside the workers
    fst::threads_fst(1)
    data.table::setDTthreads(1)
    
    # Call wrapper with pre-loaded l_dt
    # Ensure cwrap_get_allele_counts is modified to accept loci_dt directly 
    # and skip its internal load_loci_for_segment call.
    ac_file <- cwrap_get_allele_counts(
      bam_file = bam_file,
      seg = seg,
      loci_dt = l_dt,
      paired_end = paired_end,
      min_mapq = min_mapq,
      min_cov = min_cov
    )

    tmp <- tempfile(tmpdir = tempdir, fileext = ".fst")
    fst::write_fst(ac_file, tmp)
    return(tmp)
  }
  options(warn = 0)

  # Combine temporary files with allele counts results into a single data table
  # Sequential merging for memory safety
  result_list <- lapply(tmpfiles, function(f) {
    fst::read_fst(f, as.data.table = TRUE)
  })
  result <- data.table::rbindlist(result_list, use.names = TRUE, fill = TRUE)
  rm(result_list)
  gc()

  # Write to output file
  format_and_write_output(result, output_filename) # 2 lines
  # Delete temporary files
  fs::dir_delete(tempdir)
  return(output_filename)
}



#' Make SNPs
#'
#' Format and save SNP file for CNA analysis (ASCAT or BATTENBERG)
#'
#' @param sample A camdac sample object
#' @param config A camdac config object
#' @export
cmain_make_snps <- function(sample, config) {
  # Skip if counts file does not exist
  output_file <- CAMDAC::get_fpath(sample, config, "snps")
  if (fs::file_exists(output_file) & !config$overwrite) {
    logging::loginfo("Object already exists, skipping SNP profile creation for %s", paste0(sample$id), logger="CAMDAC")
    return(output_file)
  }

  ac_file <- get_fpath(sample, config, "counts")
  if (!fs::file_exists(ac_file)) {
    logging::logdebug("No counts file. Skipping SNP profile creation for %s", paste0(sample$id), logger="CAMDAC")
    return(NULL)
  }


  logging::loginfo("Making SNP profile for %s", paste0(sample$id), logger="CAMDAC")

  # Load required reference files
  gc_refs <- get_reference_files(config, "gc_per_window")
  repli_ref <- get_reference_files(config, "repli_timing")
  loci_ref <- get_reference_files(config, "loci_files")

  # Load SNP profiles
  ac_file <- get_fpath(sample, config, "counts")
  snps <- load_snp_profile(ac_file, loci_ref)
  # Ensure SNPs sorted for ASCAT analysis
  snps <- sort_genomic_dt(snps)

  # Save tumour SNPs to output file
  fs::dir_create(fs::path_dir(output_file))
  data.table::fwrite(snps, file = output_file, compress = "gzip")

  # Return
  return(output_file)
}



#' Bind SNPs
#'
#' Combing tumour-normal SNP file for CNA analysis (ASCAT or BATTENBERG)
#'
#' @param tumour A camdac sample object
#' @param normal A camdac sample object
#' @param config A camdac config object
#' @export
cmain_bind_snps <- function(tumour, normal, config) {
  tsnps_output_file <- CAMDAC::get_fpath(tumour, config, "tsnps")
  if (fs::file_exists(tsnps_output_file) & !config$overwrite) {
    logging::logdebug("Object already exists, skipping SNP profile creation for %s", paste0(tumour$id, "&", normal$id), logger="CAMDAC")
    return(tsnps_output_file)
  }

  # Load required reference files
  gc_refs <- get_reference_files(config, "gc_per_window")
  repli_ref <- get_reference_files(config, "repli_timing")

  # Check previous pipeline step was run
  tsnps_f <- get_fpath(tumour, config, "snps")
  if (!fs::file_exists(tsnps_f)) {
    logging::logwarn("Tumour SNP profiles must be created before binding for CNA calling. CAMDAC may not run correctly.", logger="CAMDAC")
    return()
  }
  tsnps <- fread_chrom(tsnps_f)

  # Merge tumor and normal
  tsnps <- bind_snps_protocol(tsnps, normal, config)

  # Filter tumor SNPs for heterozygous SNPs based on normal
  # Not necessary if normal is NULL as this is done in `bind_snps_protocol`
  # Future refactor: bind_snps_protocol should not filter in tumor-only mode
  if (!is.null(normal)) {
    het_baf <- get_het_baf(config)
    tsnps <- select_heterozygous_snps(tsnps, baf_min = het_baf[1], baf_max = het_baf[2])
  }

  # Set autosome status for calculating LogR
  is_autosome <- !(tsnps$chrom %in% c("X", "Y", "23", "24"))
  # Set normal cov for calculating LogR
  if(is.null(normal)) {
    normal_cov <- NA
  } else {
    normal_cov <- tsnps$total_counts_n
  }
  # Call LogR function
  tsnps$LogR <- calculate_logr(tsnps$total_counts, normal_cov, is_autosome)

  # Correct LogR with GC and replication timing
  tsnps <- annotate_gc(tsnps, gc_refs, n_cores = config$n_cores) # Long-running
  tsnps <- annotate_repli(tsnps, repli_ref)
  tsnps[, LogR_corr := spline_regress_logr(LogR, GC, repli)]

  # Remove low coverage singletons (far apart from other SNPs).
  tsnps <- rm_low_cov_singletons(tsnps)

  # Ensure SNPs sorted for ASCAT analysis
  tsnps <- sort_genomic_dt(tsnps)

  # Save tumour SNPs to output file
  fs::dir_create(fs::path_dir(tsnps_output_file))
  data.table::fwrite(tsnps, file = tsnps_output_file, compress = "gzip")

  # Return
  return(tsnps_output_file)
}

#' Call CNA
#'
#' Config determines whether ASCAT or Battenberg is used
#' @param tumour A camdac sample object
#' @param normal A camdac sample object
#' @param config A camdac config object
#' @export
cmain_call_cna <- function(tumour, config) {
  # Skip if file exists and overwrite is false
  cna_output_name <- get_fpath(tumour, config, "cna")
  if (fs::file_exists(cna_output_name) & !config$overwrite) {
    logging::logdebug("CNA Found. Skipping %s analysis for %s", config$cna_caller, tumour$id, logger="CAMDAC")
    return(cna_output_name)
  }

  # Skip if tsnps file does not exist
  tsnps_f <- get_fpath(tumour, config, "tsnps")
  if (!fs::file_exists(tsnps_f)) {
    logging::logwarn("No tsnps file. Skipping %s analysis for %s:%s", config$cna_caller, tumour$patient_id, tumour$id, logger="CAMDAC")
    return(NULL)
  }

  if (config$cna_caller == "ascat") {
    cna <- cmain_run_ascat(tumour, config)
  } else if (config$cna_caller == "battenberg") {
    cna <- cmain_run_battenberg(tumour, config)
  } else {
    logging::logerror("Unknown CNA caller option in config", logger="CAMDAC")
    stop()
  }

  data.table::fwrite(cna, file = cna_output_name, sep = "\t", col.names = T, quote = F)
  return(cna_output_name)
}

#' Run ASCAT.m
#'
#' Expects SNP profiles to have been created using `cmain_make_snp_profiles`
#'
#' @param tumour A camdac sample object
#' @param normal A camdac sample object
#' @param config A camdac config object
#' @export
cmain_run_ascat <- function(tumour, config) {
  logging::loginfo("Running ASCAT analysis for %s", paste0(tumour$id), logger="CAMDAC")

  # Setup output object and results directory
  out_obj <- get_fpath(tumour, config, "ascat")
  out_dir <- fs::dir_create(fs::path_dir(out_obj))

  # Load TSNPS
  tsnps <- fread_chrom(
    CAMDAC::get_fpath(tumour, config, "tsnps")
  )

  # Set CNA settings from object
  cna_settings <- config$cna_settings

  # Set Rho and Psi to NA if not given (required by ASCAT)
  if (!is.null(cna_settings$rho) & !is.null(cna_settings$psi)) {
    preset_rho <- cna_settings$rho
    preset_psi <- cna_settings$psi
  } else {
    preset_rho <- NA
    preset_psi <- NA
  }

  # Set penalty to 200 if not given
  if (is.null(cna_settings$ascat_penalty)) {
    ascat_penalty <- 200
  } else {
    ascat_penalty <- as.numeric(cna_settings$ascat_penalty)
  }

  # Log ASCAT penalty param
  logging::loginfo("Using ASCAT penalty: %s", ascat_penalty, logger="CAMDAC")

  # Run ASCAT
  ascat_results <- run_ascat.m2(tumour, tsnps,
    outdir = out_dir, rho_manual = preset_rho,
    psi_manual = preset_psi, penalty = ascat_penalty
  )

  # Write ASCAT output files. QS used to serialise for faster read/write of WGBS data. RRBS uses .RData.
  ascat_output_name <- get_fpath(tumour, config, "ascat")
  ascat_frag_name <- gsub("output.qs", "frag.qs", ascat_output_name)
  ascat_bc_name <- gsub("output.qs", "bc.qs", ascat_output_name)

  qs::qsave(ascat_results$ascat.bc, ascat_bc_name)
  qs::qsave(ascat_results$ascat.frag, ascat_frag_name)
  qs::qsave(ascat_results$ascat.output, ascat_output_name)

  # Write CNA object to file for ease

  cna <- load_cna_data(tumour, config, "ascat")

  return(cna)
}

#' Run battenberg
#'
#' Expects SNP profiles to have been created using `cmain_make_snp_profiles`
#'
#' @param tumour A camdac sample object
#' @param normal A camdac sample object
#' @param config A camdac config object
#' @export
cmain_run_battenberg <- function(tumour, config) {
  # BB operates from within output directory, therefore we switch there to start and leave before ending
  currentwd <- getwd()
  outdir <- fs::dir_create(get_fpath(tumour, config, "battenberg", dir = T))
  setwd(outdir)

  # Convert CAMDAC objects to bb inputs
  tumour_prefix <- paste0(tumour$patient_id, "-", tumour$id)
  normal_prefix <- paste0(tumour$patient_id, "-", "N")
  camdac_tsnps <- get_fpath(tumour, config, "tsnps")
  stopifnot(fs::file_exists(camdac_tsnps))
  tsnps <- fread_chrom(camdac_tsnps)

  logging::loginfo("Preparing WGBS allele counts for Battenberg", logger="CAMDAC")
  camdac_to_battenberg_allele_freqs(tsnps, tumour_prefix, normal_prefix, outdir, min_normal_depth = config$min_cov)

  logging::loginfo("Preparing WGBS BAF and logR for Battenberg", logger="CAMDAC")
  prepare_wgbs_files <- camdac_to_battenberg_prepare_wgbs(tumour_prefix, normal_prefix, camdac_tsnps, outdir)

  logging::loginfo("Running Battenberg for %s", paste0(tumour$id), logger="CAMDAC")
  # Define battenberg inputs.
  tumourname <- tumour_prefix
  normalname <- normal_prefix
  ismale <- ifelse(tumour$sex == "XY", TRUE, FALSE)

  # Setup battenberg references
  # `get_reference_files` returns files in subdirectory, so to get root we take the parent of the first file returned.
  bb_38_dir <- fs::path_dir(get_reference_files(config, "battenberg"))[[1]]
  beagleref.template <- paste0(bb_38_dir, "/beagle5/chrCHROMNAME.1kg.phase3.v5a.vcf.gz")
  beagleplink.template <- paste0(bb_38_dir, "/beagle5/plink.chrCHROMNAME.map")
  problemloci <- paste0(bb_38_dir, "/probloci/probloci.txt.gz")
  imputeinfofile <- create_impute_info_file(bb_38_dir, outdir) # Created from template.

  # Set beagle software path. CAMDAC config creation fits by default.
  beaglejar <- config$beaglejar

  # Set default RHO (purity) and PSI (ploidy) based on config
  cna_settings = config$cna_settings
  if (!is.null(cna_settings$rho) & !is.null(cna_settings$psi)) {
    use_preset_rho_psi <- T
    preset_rho <- cna_settings$rho
    preset_psi <- cna_settings$psi
  } else {
    use_preset_rho_psi <- F
    preset_rho <- NA
    preset_psi <- NA
  }

  # Limit number of cores to 6 to avoid battenberg memory errors.
  # Note. Battenberg cores > 6 gives out of memory error
  javajre = ifelse(is.null(cna_settings$java), "java", cna_settings$java)
  bb_cores = ifelse(is.null(cna_settings$cores), 6, cna_settings$cores)
  beaglemaxmem = ifelse(is.null(cna_settings$beaglemaxmem), 10, cna_settings$beaglemaxmem)
  if (bb_cores > 6){
    logging::logwarn("Battenberg may raise out of memory errors if given too many cores.", logger="CAMDAC")
  }
  min_normal_depth <- config$min_cov

  # Run battenberg
  #   We could add another (optional) config parameter for battenberg cores?
  battenberg_wgbs_wrapper(tumourname, normalname, imputeinfofile, problemloci, ismale, beaglejar,
    beagleref.template, beagleplink.template,
    phasing_gamma = 2, nthreads = bb_cores,
    use_preset_rho_psi = use_preset_rho_psi, preset_rho = preset_rho,
    min_normal_depth = min_normal_depth, preset_psi = preset_psi, javajre = javajre,
    beaglemaxmem = beaglemaxmem
  )

  logging::loginfo("Saving Battenberg results.", logger="CAMDAC")
  cna <- load_cna_data(tumour, config, "battenberg")

  setwd(currentwd) # Return to original directory
  return(cna)
}

#' Make methylation
#'
#' Pre-process methylation from allele counts for CAMDAC deconvolution
#'
#' @param sample A camdac sample object
#' @param config A camdac config object
#' @export
cmain_make_methylation_profile <- function(sample, config) {
  # Skip if methylation file exists for sample
  output_file <- get_fpath(sample, config, "meth")
  if (fs::file_exists(output_file)) {
    logging::loginfo("Methylation profile already exists for %s %s", sample$patient_id, sample$id, logger="CAMDAC")
    return()
  }

  ac_file <- get_fpath(sample, config, "counts")
  if (!fs::file_exists(ac_file)) {
    logging::logdebug("No counts file. Skipping methylation profile for %s %s", sample$patient_id, sample$id, logger="CAMDAC")
    return()
  }

  logging::loginfo("Preprocessing methylation data: %s", sample$id, logger="CAMDAC")
  allele_counts <- data.table::fread(ac_file)
  methylation <- process_methylation(allele_counts, min_meth_loci_reads = config$min_cov,
                                     het_baf = get_het_baf(config))
  rm(allele_counts)

  logging::loginfo("Calculating HDI: %s", sample$id, logger="CAMDAC")
  hdi <- calculate_counts_hdi(methylation$M, methylation$UM, n_cores = config$n_cores)
  methylation <- cbind(methylation, hdi)
  rm(hdi)

  logging::loginfo("Saving methylation profile: %s %s", sample$patient_id, sample$id, logger="CAMDAC")
  fs::dir_create(fs::path_dir(output_file))
  data.table::fwrite(methylation, file = output_file)
  return(output_file)
}

#' Deconvolve methylation
#'
#' @param tumour A camdac sample object
#' @param normal A camdac sample object
#' @param config A camdac config object
#' @export
cmain_deconvolve_methylation <- function(tumour, normal, config) {
  if (!file.exists(get_fpath(tumour, config, "meth"))) {
    logging::loginfo("No methylation file for tumor. Skipping deconvolution for %s", paste0(tumour$patient_id, ":", tumour$id), logger="CAMDAC")
    return()
  }
  if (!file.exists(get_fpath(normal, config, "meth"))) {
    logging::loginfo("No methylation file for normal infiltrates. Skipping deconvolution for %s", paste0(tumour$patient_id, ":", tumour$id), logger="CAMDAC")
    return()
  }
  outfile <- get_fpath(tumour, config, "pure")
  if (file.exists(outfile) && !config$overwrite) {
    logging::loginfo("Pure tumour methylation exists. Skipping deconvolution for %s", paste0(tumour$patient_id, ":", tumour$id), logger="CAMDAC")
    return(outfile)
  }

  logging::loginfo("Combining tumour-normal methylation: %s", tumour$patient_id, logger="CAMDAC")
  # Load DNAme data and merge (one function)
  t_meth <- fread_chrom(get_fpath(tumour, config, "meth"))
  n_meth <- fread_chrom(get_fpath(normal, config, "meth"))
  meth_c <- combine_tumour_normal_methylation(t_meth, n_meth)

  logging::loginfo("Annotating CNAs: %s", paste0(tumour$id, ":", normal$id), logger="CAMDAC")
  # Load copy number data from ascat.output and annotate CGs.
  cna <- fread_chrom(get_fpath(tumour, config, "cna"))
  meth_c <- annotate_cgs_with_cnas(meth_c, cna)

  logging::loginfo("Deconvolving DNAme: %s", tumour$patient_id, logger="CAMDAC")
  # Calculate m_t
  meth_c <- deconvolve_bulk_methylation(meth_c)

  # Filter: CN=0 , effective cov_t>= 3, is.na(mt-raw)
  meth_c <- filter_deconvolved_methylation(meth_c)

  logging::loginfo("Calculating pure_tumour HDI: %s", tumour$patient_id, logger="CAMDAC")
  # Calculate m_t HDI # parallel, long-running function
  meth_c <- calculate_m_t_hdi_norm(meth_c)

  data.table::fwrite(meth_c, outfile)
}

#' Call tumour-normal DMPs
#'
#' Single-sample DMP calling on CAMDAC-deconvolved data
#'
#' @param tumour A camdac sample object
#' @param normal A camdac sample object
#' @param config A camdac config object
#' @export
cmain_call_dmps <- function(tumour, normal, config) {
  if (!file.exists(get_fpath(tumour, config, "pure"))) {
    logging::logingo("No purified methylation file for tumor. Skipping deconvolution for %s", paste0(tumour$patient_id, ":", tumour$id), logger="CAMDAC")
    return()
  }

  if (is.null(normal)) {
    logging::loginfo("No cell of origin provided. Skipping DMP calling for %s", paste0(tumour$patient_id, ":", tumour$id), logger="CAMDAC")
    return()
  }

  output_filename <- get_fpath(tumour, config, "dmps")
  if (file.exists(output_filename) && !config$overwrite) {
    logging::loginfo("Skipping DMP calling for %s", paste0(tumour$patient_id, ":", tumour$id), logger="CAMDAC")
    return(output_filename)
  }

  logging::loginfo("Calling differentially methylated positions.", logger="CAMDAC")
  # Call DMPs between tumour and normal
  pmeth <- fread_chrom(get_fpath(tumour, config, "pure"))
  nmeth <- fread_chrom(get_fpath(normal, config, "meth"))

  # Ensure tumour and normal subset to the same CpGs only.
  overlaps <- findOverlaps(
    GRanges(seqnames = pmeth$chrom, ranges = IRanges(pmeth$start, pmeth$end)),
    GRanges(seqnames = nmeth$chrom, ranges = IRanges(nmeth$start, nmeth$end)),
    type = "equal"
  )
  pmeth <- pmeth[queryHits(overlaps), ]
  nmeth <- nmeth[subjectHits(overlaps), ]

  tmeth <- call_dmps(pmeth, nmeth, effect_size = 0.2, prob = 0.99, itersplit = 5e5, ncores = config$n_cores)
  tmeth_outfile <- get_fpath(tumour, config, "dmps")
  fst::write_fst(tmeth, tmeth_outfile)
}

#' Call tumour-normal DMRs
#'
#' Single-sample DMR calling on CAMDAC DMP data
#'
#' @param tumour A camdac sample object
#' @param normal A camdac sample object
#' @param config A camdac config object
#' @export
cmain_call_dmrs <- function(tumour, config) {
  dmp_outfile <- get_fpath(tumour, config, "dmps")
  if (!fs::file_exists(dmp_outfile)) {
    logging::loginfo("No DMPs file. Skipping DMR calling for %s", paste0(tumour$patient_id, ":", tumour$id), logger="CAMDAC")
    return()
  }

  output_filename <- get_fpath(tumour, config, "dmrs")
  if (file.exists(output_filename) && !config$overwrite) {
    logging::loginfo("Skipping DMR calling for %s", paste0(tumour$patient_id, ":", tumour$id), logger="CAMDAC")
    return(output_filename)
  }

  logging::loginfo("Calling differentially methylated regions.", logger="CAMDAC")
  tmeth_outfile <- get_fpath(tumour, config, "dmps")
  tmeth_dmps <- fst::read_fst(tmeth_outfile, as.data.table = T)
  regions_file <- CAMDAC::get_reference_files(config, "annotations", "*all_regions_annotations*")
  regions_annotations <- data.table::fread(regions_file)
  tmeth_dmrs <- call_dmrs(tmeth_dmps, regions_annotations, n_cores = config$n_cores)
  tmeth_dmrs_outfile <- get_fpath(tumour, config, "dmrs")
  fst::write_fst(tmeth_dmrs, tmeth_dmrs_outfile)
}
