#' Sort a data table with genomic coordinates
#' @param dt An object that is a data.table
#' @param with_chr A boolean to indicate whether the chrom field has UCSC (TRUE) or NCBI (FALSE) format
#' @export
sort_genomic_dt <- function(dt, with_chr = F) {
  if (with_chr) {
    fact_levels <- paste0("chr", c(1:22, "X", "Y"))
  } else {
    fact_levels <- c(1:22, "X", "Y")
  }
  dt[, chrom := factor(chrom, levels = fact_levels)]
  return(dt[order(chrom, POS)])
}

load_camdac_opts_from_input <- function(sample_id, input_file, outdir, refdir) {
  data <- read.table(input_file) %>%
    dplyr::filter(V1 == sample_id) %>%
    unlist() %>%
    as.character()
  opt <- list()
  opt$patient_id <- data[1]
  opt$tumour_bam <- data[2]
  opt$normal_bam <- data[3]
  opt$sex <- data[4]
  opt$reference_dir <- refdir
  opt$outdir <- outdir

  tumour <- CamSample(
    patient_id = opt$patient_id,
    sex = opt$sex,
    id = "T",
    bam = opt$tumour_bam
  )

  normal <- CamSample(
    patient_id = opt$patient_id,
    sex = opt$sex,
    id = "N",
    bam = opt$normal_bam
  )

  config <- CamConfig(
    refs = opt$reference_dir,
    outdir = opt$outdir,
    build = "hg38",
    bsseq = "wgbs",
    lib = "pe",
    n_cores = 10,
    n_seg_split = 1000
  )

  return(list(tumour, normal, config))
}

setup_cna_inject_subdir <- function(tumour, normal, config, subdir_name) {
  # Name subdirectory
  wgs_outdir <- fs::path(config$outdir, subdir_name)

  # Sym-link allele counts and tsnps file
  allele_counts_t <- get_fpath(tumour, config, "counts")
  wgs_allele_counts_t <- fs::path(wgs_outdir, gsub(config$outdir, "", allele_counts_t))

  allele_counts_n <- get_fpath(normal, config, "counts")
  wgs_allele_counts_n <- fs::path(wgs_outdir, gsub(config$outdir, "", allele_counts_n))

  tsnps_f <- get_fpath(tumour, config, "tsnps")
  wgs_tsnps_f <- fs::path(wgs_outdir, gsub(config$outdir, "", tsnps_f))

  # Ensure parent directories exist fore ach new file
  create_parent <- function(x) fs::dir_create(fs::path_dir(x))
  create_calls <- sapply(
    c(wgs_allele_counts_t, wgs_allele_counts_n, wgs_tsnps_f),
    create_parent
  )

  # Create symlinks and update config to new output directory
  fs::file_copy(allele_counts_t, wgs_allele_counts_t, overwrite = T)
  fs::file_copy(allele_counts_n, wgs_allele_counts_n, overwrite = T)
  fs::file_copy(tsnps_f, wgs_tsnps_f, overwrite = T)

  # Update config outdir
  config$outdir <- wgs_outdir
  return(config)
}

# Cache existing CAMDAC results into a sub-directory so that the current ones can be
# overwritten by the refitting pipeline
#    Decided this is unnecessary as the initial results were so wrong.
# setup_cache_refit <- function(tumour, normal, config, cache_path){
#
# }


#' Parse ASCAT and Battenberg output directories to load CNA data
#'
#'  See "annotate_copy_number" func
#' A function required to load copy number for a tumour sample from camdac, either ascat or bb,
#'   result should be: chrom, start, end, nA, nB, CN (total), seg_min and seg_max.
#'   This should also include the purity and ploidy. As a separate list?
#'   note that seg_min and seg_max are actually duplicates of the start and end columns, required to
#'   keep track of the ascat segment positions after overalp
#'      WARN: This drops sex chromosome but not implimented. Also should drops CN=0 (hom del) regions
#' @export
load_cna_data <- function(tumour, config, data_type) {
  if (data_type == "ascat") {
    return(
      load_cna_data_ascat(tumour, config)
    )
  } else if (data_type == "battenberg") {
    return(
      load_cna_data_battenberg(tumour, config)
    )
  } else {
    stop("Invalid data type argument given")
  }
}


load_cna_data_ascat <- function(tumour, config) {
  ascat.output <- qs::qread(get_fpath(tumour, config, "ascat"))
  purity <- ascat.output$aberrantcellfraction
  ploidy <- ascat.output$ploidy
  fit <- ascat.output$goodnessOfFit

  seg <- ascat.output$segments_raw
  cna_clean <- data.table(
    chrom = factor(seg$chr, levels = c(1:22, "X", "Y")),
    start = as.numeric(as.character(seg$startpos)),
    end = as.numeric(as.character(seg$endpos)),
    major_cn = seg$nMajor, minor_cn = seg$nMinor
  )

  setkeyv(cna_clean, cols = c("chrom", "start", "end"))

  cna_clean$purity <- purity
  cna_clean$ploidy <- ploidy
  cna_clean$fit <- fit
  cna_clean$pipeline <- "ascat"
  return(cna_clean)
}

load_cna_data_ascat_wgs <- function(ascat_output_file) {
  load(ascat_output_file)
  purity <- ascat.output$aberrantcellfraction
  ploidy <- ascat.output$ploidy
  fit <- ascat.output$goodnessOfFit

  seg <- ascat.output$segments_raw
  cna_clean <- data.table(
    chrom = factor(seg$chr, levels = c(1:22, "X", "Y")),
    start = as.numeric(as.character(seg$startpos)),
    end = as.numeric(as.character(seg$endpos)),
    nA = seg$nMajor, nB = seg$nMinor
  )

  setkeyv(cna_clean, cols = c("chrom", "start", "end"))

  result <- list(
    purity = purity, ploidy = ploidy, fit = fit, ascna = cna_clean
  )

  return(result)
}

load_cna_data_battenberg <- function(tumour, config, bb_raw = FALSE, bb_dir = NA, cna_glob="*_copynumber.txt") {
  # Allows us to use this helper for non-CAMDAC directories
  if (is.na(bb_dir)) {
    bb_dir <- fs::path_dir(get_fpath(tumour, config, "battenberg"))
  }

  # Skip if expected files don't exist
  pp_file <- fs::dir_ls(bb_dir, glob = "*purity_ploidy.txt*")
  cna_file <- fs::dir_ls(bb_dir, glob = cna_glob)
  if (length(pp_file) == 0 | length(cna_file) == 0) {
    return(NULL)
  }
  
  # Load purity and ploidy
  pp <- data.table::fread(pp_file)
  fit_file <- fs::dir_ls(bb_dir, glob = "*rho_and_psi.txt")
  ff <- suppressWarnings(data.table::fread(fit_file))
  pp$fit <- round(ff[is.best == T]$distance * 100, 3)

  # Load cna file
  cna_file <- cna_file[!grepl("chrX", cna_file)]
  bb_cna <- data.table::fread(cna_file)
  bb_cna_fields <- c(
    "chr", "startpos", "endpos", "nMaj1_A", "nMin1_A",
    "frac1_A", "nMaj2_A", "nMin2_A", "frac2_A"
  )
  bb_cna <- bb_cna[, ..bb_cna_fields]
  bb_cna <- bb_cna[!is.na(nMaj1_A)]

  # Ensure Maj/Min2 are integer. Required when NA in field for compleetely clonal sample is read
  bb_cna$nMaj2_A <- as.integer(bb_cna$nMaj2_A)
  bb_cna$nMin2_A <- as.integer(bb_cna$nMin2_A)

  # Select major copy number from joint solutions
  bb_cna[, selector := (bb_cna$frac1_A > bb_cna$frac2_A) | is.na(bb_cna$frac2_A)]
  bb_cna[, nA := data.table::fifelse(
    selector, nMaj1_A, nMaj2_A
  )]
  bb_cna[, nB := data.table::fifelse(
    selector, nMin1_A, nMin2_A
  )]

  # Ensure nA is always nMajor
  bb_cna[nA<nB, `:=`(nA=nB, nB=nA)]
  data.table::setnames(bb_cna, "nA", "major_cn")
  data.table::setnames(bb_cna, "nB", "minor_cn")

  # Return if raw data required
  if (bb_raw) {
    return(bb_cna)
  }

  # Finalise data for export
  cna_clean <- bb_cna[, .(
    chrom = factor(chr, levels = c(1:22, "X", "Y")), start = startpos, end = endpos,
    major_cn, minor_cn
  )]
  setkeyv(cna_clean, cols = c("chrom", "start", "end"))

  cna_clean$purity <- pp$purity
  cna_clean$ploidy <- pp$ploidy
  cna_clean$fit <- pp$fit
  cna_clean$pipeline <- "battenberg"
  return(cna_clean)
}

# Helper to load clonal profile from battenberg output directory
load_clonal_bb <- function(bb_dir) {
  # Meta
  sample_id <- fs::path_file(bb_dir)

  # Load purity and ploidy
  pp_file <- fs::dir_ls(bb_dir, glob = "*purity_ploidy.txt*")
  if(length(pp_file) == 0){
    return(data.table())
  }
  pp <- data.table::fread(pp_file)
  fit_file <- fs::dir_ls(bb_dir, glob = "*rho_and_psi.txt")
  if(length(fit_file) == 0){
    return(data.table())
  }
  ff <- suppressWarnings(data.table::fread(fit_file))
  pp$fit <- round(ff[is.best == T]$distance * 100, 3)

  # Load cna file
  cna_file <- fs::dir_ls(bb_dir, recurse=T, regexp = "(copynumber|subclones).txt")
  cna_file <- cna_file[!grepl("chrX", cna_file)][[1]]
  bb_cna <- data.table::fread(cna_file)
  bb_cna_fields <- c(
    "chr", "startpos", "endpos", "nMaj1_A", "nMin1_A",
    "frac1_A", "nMaj2_A", "nMin2_A", "frac2_A"
  )
  bb_cna <- bb_cna[, ..bb_cna_fields]
  bb_cna <- bb_cna[!is.na(nMaj1_A)]

  # Ensure Maj/Min2 are integer. Required when NA in field for compleetely clonal sample is read
  bb_cna$nMaj2_A <- as.integer(bb_cna$nMaj2_A)
  bb_cna$nMin2_A <- as.integer(bb_cna$nMin2_A)

  # Select major copy number from joint solutions
  bb_cna[, selector := (bb_cna$frac1_A > bb_cna$frac2_A) | is.na(bb_cna$frac2_A)]
  bb_cna[, nA := data.table::fifelse(
    selector, nMaj1_A, nMaj2_A
  )]
  bb_cna[, nB := data.table::fifelse(
    selector, nMin1_A, nMin2_A
  )]
  bb_cna[, CN := nA + nB]

  # Finalise data for export
  cna_clean <- bb_cna[, .(
    chrom = factor(chr, levels = c(1:22, "X", "Y")), start = startpos, end = endpos,
    nA, nB, CN
  )]
  setkeyv(cna_clean, cols = c("chrom", "start", "end"))

  cna_clean$sample_id <- sample_id
  cna_clean$purity <- pp$purity
  cna_clean$ploidy <- pp$ploidy
  cna_clean$fit <- pp$fit

  return(cna_clean)
}

camdac_winsorize_tsnps <- function(tumour, config) {
  # Read data, winsorize BAF, delete outliers at 0/1 & write
  tsnps_output_file <- CAMDAC::get_fpath(tumour, config, "tsnps")
  tsnps <- data.table::fread(tsnps_output_file)
  tsnps_hets <- tsnps[between(BAFr_n, 0.15, 0.85), .(chrom, POS, BAFr)]
  baf_outliers <- winsorize(tsnps_hets$BAFr)$outliers

  # CAMDAC rule : We remove winsorize outliers that are within BAF 0 and 1
  # so that we aren't artificially removing 0s and 1s at imbalanced regions
  tsnps_hets <- tsnps_hets[baf_outliers][BAFr == 0 | BAFr == 1]

  setkey(tsnps, chrom, POS)
  tsnps <- tsnps[!tsnps_hets]
  tsnps <- sort_genomic_dt(tsnps)
  data.table::fwrite(tsnps, tsnps_output_file)
  return(tsnps_output_file)
}

chelper_import_pon_meth <- function(tumour, normal_id, config, pon_file) {
  # Imports PON file into the same patient folder as the tumour sample.
  normal_pon_tpid <- CamSample(
    tumour$patient_id, tumour$sex, normal_id, "normal", NA
  )
  outfile <- get_fpath(normal_pon_tpid, config, "meth")
  outdir <- fs::path_dir(outfile)
  fs::dir_create(outdir)
  fs::file_copy(pon_file, outfile, overwrite = T)
  return(normal_pon_tpid) # Normal sample for deconvolution
}

read_segments_bed <- function(bed_file) {
  # Read segments from bed file
  segments <- data.table::fread(bed_file, header = FALSE)
  # Read as GRanges
  segments <- GRanges(segments$V1, IRanges(segments$V2, segments$V3))

  # Combine overlapping segments
  segments <- reduce(segments)

  # Convert to GRangesList
  segments <- split(segments, seq_len(length(segments)))

  return(segments)
}

fread_chrom <- function(x, ...) {
  # Read a file with a chrom column and ensure it is a factor
  # Used for counts and snp files where X and Y are missing
  x <- data.table::fread(x, ...)
  x$chrom <- as.character(x$chrom)
  if (stringr::str_starts(x$chrom[[1]], "chr")) {
    x$chrom <- gsub("chr", "", x$chrom)
  }
  return(x)
}

#' Manually assign output file to CAMDAC sample
#' @param sample CamSample object
#' @param config CamConfig object
#' @param code Code for output file. See `vignettes("output")` for descriptions.
#' @param file Path to file to copy to expected location
#' @export
attach_output <- function(sample, config, code, file) {
  # Validate external CNA files before attaching to CAMDAC
  if (code == "cna" | code == "asm_cna") {
    cna <- validate_cna(data.table::fread(file))
  }

  # Get the expected output file path
  exp <- get_fpath(sample, config, code)

  # Ensure directory exists
  fs::dir_create(fs::path_dir(exp))

  # Copy file to expected location
  fs::file_copy(file, exp, overwrite = TRUE)
}

# Validate CNA object
validate_cna <- function(cna) {
  if (is.null(cna)) {
    return(NULL)
  }

  # Check expected number of columns. Rename and clean as per docs.
  stopifnot(ncol(cna) >= 7)
  names(cna)[1:7] <- c("chrom", "start", "end", "major_cn", "minor_cn", "purity", "ploidy")
  cna$chrom <- stringr::str_remove(cna$chrom, "chr")
  cna$chrom <- factor(cna$chrom, levels = c(1:22, "X", "Y"))
  cna <- as.data.table(cna)[order(chrom, start)]
  return(cna)
}

# Get ASM snps as granges
load_asm_snps_gr <- function(camsample, config) {
  # Load ASM SNPs from file
  hets_file <- get_fpath(camsample, config, "asm_snps")
  snps <- data.table::fread(hets_file)
  snps_gr <- GRanges(
    seqnames = snps$chrom,
    ranges = IRanges(start = snps$pos, end = snps$pos),
    strand = "*"
  )
  seqlevelsStyle(snps_gr) <- "UCSC"
  snps_gr$ref <- snps$ref
  snps_gr$alt <- snps$alt
  snps_gr$hap_id <- seq(length(snps_gr))

  return(snps_gr)
}

camdac_to_bedgraph <- function(x, outfile){
    # Convert CAMDAC allele couns file to bedgraph format
    # Output is headerless tab-delimited file with the fields 1=chr, 2=start, 3=M, 4=UM

    # Set methylation and coverage fields based on input file name
    fields = dplyr::case_when(
        stringr::str_ends(x, "SNPs.CpGs.all.sorted.csv.gz") ~ c("total_counts_m", "m"),
        stringr::str_ends(x, "m.csv.gz") ~ c("cov", "m"),
        stringr::str_ends(x, "pure.csv.gz") ~ c("cov_t", "m_t")
    )
    if(all(is.na(fields))){
        logwarn("Unrecognised file format. No bedgraph created for {x}")
        return(NULL)
    }
    counts_field = dplyr::sym(fields[1])
    m_field = dplyr::sym(fields[2])

    # Read data
    x = data.table::fread(x)
    # Ensure UCSC format
    is_ucsc = grepl("chr", x$chrom[[1]])
    if(!is_ucsc){
        x$chrom = paste0("chr", x$chrom)
    }

    # Drop any SNP-only positions
    x = x[(end - start)>0,]
    
    # Set start for CCGG sites (from RRBS)
    x[, nstart := ifelse( (end - start) == 3, start + 1, start)] 

    # Calculate total counts
    xbg = x[, .(chrom, nstart)]
    xbg$M = round(x[[counts_field]]*x[[m_field]],0)
    xbg$UM = x[[counts_field]] - xbg$M
    xbg = xbg[!is.na(M) & !is.na(UM),]

    # Write out to bedgraph
    data.table::fwrite(xbg, outfile, sep="\t", quote=F, col.names=F)

    return(outfile)
}



# Apply `fun` to a list of small, self-contained chunks using PSOCK workers.
#
# The package used to reach for `parallel::mclapply`/`mcmapply` for this kind of
# row-wise work. Those fork, and a forked child accumulates copy-on-write pages
# as R's garbage collector walks the object headers of the parent's heap. When
# the parent is holding a multi-gigabyte data.table -- as it is during
# deconvolution and DMP calling -- peak memory grows as roughly
# `n_cores x parent heap`, which is why both steps died at 64 GB on a 4.3M-CpG
# RRBS sample (known issues 4.4).
#
# PSOCK workers start from a clean heap and are sent only the chunk they are
# given, so peak memory is bounded by chunk size and is independent of how large
# the table is in the parent.
#
# Two things to get right when calling this:
#   * `fun` is serialised to the workers along with its enclosing environment.
#     Pass a function that closes over nothing large, or reset its environment
#     with `environment(fun) <- baseenv()` first, or the big table travels with
#     it and the saving is lost.
#   * set `set_rng_stream = TRUE` whenever `fun` draws random numbers. PSOCK
#     workers do not inherit the parent's RNG state; without an explicit stream
#     they fall back on self-seeding from the clock and their pid.
run_in_chunks <- function(parts, fun, ..., n_cores = 1, set_rng_stream = FALSE) {
    n_cores <- max(1L, min(as.integer(n_cores), length(parts)))
    if (n_cores == 1L) {
        return(lapply(parts, fun, ...))
    }
    cl <- parallel::makeCluster(n_cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    if (isTRUE(set_rng_stream)) {
        parallel::clusterSetRNGStream(cl)
    }
    parallel::parLapply(cl, parts, fun, ...)
}


# Split `seq_len(n)` into contiguous index chunks of at most `chunk` elements.
chunk_indices <- function(n, chunk) {
    chunk <- max(1L, as.integer(chunk))
    lapply(seq.int(1L, n, by = chunk),
           function(s) seq.int(s, min(s + chunk - 1L, n)))
}
