# load required R packages (see README for installation)
library(GenomicAlignments)
library(GenomicRanges)
library(Rsamtools)
library(rtracklayer)
library(ComplexHeatmap)
library(limma)
library(data.table)
library(Matrix)
library(ggplot2)
library(ggrepel)
library(ggtext)
library(patchwork)
library(gridExtra)
library(circlize)

# defines S4 class "seqExperiment" with specific attributes and predefined data types
setClass(
  "seqExperiment",
  slots = list(
    region_counts = "numeric",
    mapping_stats = "table",
    bimapping_counts = "numeric", 
    region_reads = "list",
    bimapping_reads = "list",
    chromosome_mappings = "list",
    repeat_mappings = "list"
  ),
  prototype = list(
    chromosome_mappings = list(),
    repeat_mappings = list()
  )
)

# constructor function for the "seqExperiment" S4 class
create_seqExperiment <- function(regionCounts, mappingStats, bimappingCounts, regionReads, bimappingReads) {
  new("seqExperiment",
      region_counts = regionCounts,
      mapping_stats = mappingStats,
      bimapping_counts = bimappingCounts,
      region_reads = regionReads,
      bimapping_reads = bimappingReads
  )
}

# defines an S4 generic function "plotBimapping" interface
setGeneric(
  name = "plotBimapping",
  def = function(seqExperiment) {
    standardGeneric("plotBimapping")
  }
)

# defines what "plotBimapping" does for "seqExperiment": takes the bimapping_counts and region_counts stored in the object and builds a 3-panel summary plot of reads mapping to pairs of regions
setMethod("plotBimapping", "seqExperiment", function(seqExperiment) {
  
  # extract bimapping statistics and region counts
  bimapping_counts <- seqExperiment@bimapping_counts
  region_counts <- seqExperiment@region_counts
  
  # convert to a data frame, filter out zero counts, and sort by count
  bimapping_df <- as.data.frame(bimapping_counts, stringsAsFactors = FALSE)
  bimapping_df$Combination <- rownames(bimapping_df)
  colnames(bimapping_df) <- c("Count", "Combination")
  
  # filter out zero counts and sort in descending order
  bimapping_df <- bimapping_df[bimapping_df$Count > 0, ]
  bimapping_df <- bimapping_df[order(-bimapping_df$Count), ]
  
  # add log10 counts to the data frame
  bimapping_df$Log10Count <- log10(bimapping_df$Count)
  
  # compute Ratio based on the minimum count for each pair of regions
  bimapping_df$Ratio <- sapply(bimapping_df$Combination, function(pair) {
    regions <- strsplit(pair, " & ")[[1]]
    count1 <- region_counts[regions[1]]
    count2 <- region_counts[regions[2]]
    
    # ensure the denominator is not "rest"
    if ("rest" %in% regions) {
      min_count_region <- setdiff(regions, "rest")  
      min_count <- region_counts[min_count_region]
    } else {
      min_count <- min(count1, count2, na.rm = TRUE)
    }
    
    return(bimapping_df$Count[bimapping_df$Combination == pair] / min_count)
  })
  
  # identify the denominator region
  bimapping_df$DenominatorRegion <- sapply(bimapping_df$Combination, function(pair) {
    regions <- strsplit(pair, " & ")[[1]]
    count1 <- region_counts[regions[1]]
    count2 <- region_counts[regions[2]]
    
    # ensure "rest" is never the denominator
    if ("rest" %in% regions) {
      return(setdiff(regions, "rest"))  
    }
    
    if (is.na(count1) | is.na(count2)) return(NA)  # handle missing values
    return(ifelse(count1 < count2, regions[1], regions[2]))
  })
  
  # ensure Combination is a factor with correct levels (reversed)
  bimapping_df$Combination <- factor(bimapping_df$Combination, levels = rev(bimapping_df$Combination))
  
  # format y-axis labels with *italic* denominator region, ensuring correct order
  formatted_labels <- sapply(levels(bimapping_df$Combination), function(comb) {
    denom <- bimapping_df$DenominatorRegion[bimapping_df$Combination == comb]
    if (!is.na(denom)) {
      parts <- strsplit(comb, " & ")[[1]]
      formatted <- ifelse(parts == denom, paste0("<i>", parts, "</i>"), parts)
      return(paste(formatted, collapse = " & "))
    } else {
      return(comb)  # if NA, return original
    }
  })
  names(formatted_labels) <- levels(bimapping_df$Combination)
  
  # horizontal bar plot for Log10 Counts (with correctly ordered y-axis labels)
  p1 <- ggplot(bimapping_df, aes(y = Combination, x = Log10Count)) +
    geom_bar(stat = "identity", fill = "steelblue") +
    scale_y_discrete(labels = formatted_labels) +
    labs(
      title = "Reads Mapping to Each Combination of Regions",
      y = "Combination of Regions",
      x = "Log10(Count)"
    ) +
    theme_minimal() +
    theme(axis.text.y = element_markdown())  # enable italics rendering
  
  # horizontal bar plot for Ratio (without y-axis labels)
  p2 <- ggplot(bimapping_df, aes(y = Combination, x = Ratio)) +
    geom_bar(stat = "identity", fill = "tomato") +
    labs(
      title = "",
      y = NULL,
      x = "Ratio"
    ) +
    theme_minimal() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  
  # table-like text visualization (without y-axis labels)
  p3 <- ggplot(bimapping_df, aes(y = Combination)) +
    # first text for Count at x = 0.2
    geom_text(aes(x = 0.01, label = Count), hjust = 0, size = 2.5) +
    # second text for FoldChange at x = 1.2
    geom_text(aes(x = 1.01, label = round(Ratio, 4)), hjust = 0, color = "black", size = 2.5) +
    # set xlim to create space between columns
    # add vertical lines at x = 0 and x = 1
    geom_vline(xintercept = c(0, 1), linetype = "solid", color = "black", linewidth = 0.2) +
    # add horizontal lines between each combination
    geom_hline(yintercept = seq_along(bimapping_df$Combination) - 0.5, linetype = "solid", color = "black", linewidth = 0.2) +
    labs(y = NULL, x = NULL) +
    theme_minimal() +
    scale_x_continuous(
      breaks = c(0.5, 1.5), 
      limits = c(0, 2),
      labels = c("Count", "Ratio"),
      position = "top"
    ) +
    theme(
      axis.text.y = element_blank(), 
      axis.ticks.y = element_blank(), 
      axis.text.x = element_text(size = 8),
      axis.title.x = element_blank(),
      axis.ticks.x = element_blank()
    )
  
  
  # combine all plots into a single layout with correct alignment
  final_plot <- p1 + p2 + p3 + 
    plot_layout(ncol = 3, widths = c(2, 2, 2))
  
  return(final_plot)
})

# defines an S4 generic function "plotChromosomeSummary" interface
setGeneric("plotChromosomeSummary", function(seqExperiment, regionTypes) {
  standardGeneric("plotChromosomeSummary")
})

# defines what "plotChromosomeSummary" does for "seqExperiment": visualize the distribution of unique and shared read IDs across chromosomes for each selected region category
setMethod("plotChromosomeSummary", "seqExperiment", function(seqExperiment, regionTypes) {
  # ensure regions is a character vector
  if (!is.character(regionTypes)) {
    stop("Regions should be a character vector.")
  }
  
  # loop over the specified regions and generate a plot for each
  for (region in regionTypes) {
    # check if the region exists in chromosome_mappings
    if (!(region %in% names(seqExperiment@chromosome_mappings))) {
      warning(paste("Region", region, "not found in chromosome_mappings. Skipping."))
      next
    }
    
    # extract chromosome counts for the specified region
    chromosome_summary <- seqExperiment@chromosome_mappings[[region]]$chromosome_counts
    
    # ensure chromosomeSummary exists
    if (is.null(chromosome_summary)) {
      warning(paste("chromosome_counts is missing from region", region, "in the seqExperiment object. Skipping."))
      next
    }
    
    # reshape the data for ggplot
    chromosome_summary_long <- reshape2::melt(chromosome_summary, id = "seqnames", variable.name = "read_type")
    
    # create the bar plot using ggplot
    barplot <- ggplot(chromosome_summary_long, aes(x = seqnames, fill = read_type, y = value)) +
      geom_bar(position = "stack", stat = "identity") +
      labs(
        title = paste("Unique and Shared Read IDs per Chromosome in", region, "region"),
        x = "Chromosome",
        y = "Number of Read IDs",
        fill = "Read Type"
      ) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      scale_fill_manual(values = c("Unique" = "steelblue", "Shared" = "orange")) +
      scale_y_continuous(labels = scales::comma)
    
    # Print the plot
    print(barplot)
  }
})

# defines an S4 generic function "plotChromosomeHC" interface
setGeneric("plotChromosomeHC", function(seqExperiment, regionTypes, method = "raw") {
  standardGeneric("plotChromosomeHC")
})

# defines what "plotChromosomeHC" does for "seqExperiment": visualize and hierarchically cluster chromosomes based on the read IDs they share within a specific region category
setMethod("plotChromosomeHC", "seqExperiment", function(seqExperiment, regionTypes, method = "raw") {
  
  # ensure regions is a character vector
  if (!is.character(regionTypes)) {
    stop("Regions should be a character vector.")
  }
  
  for (region in regionTypes) {
    if (!(region %in% names(seqExperiment@chromosome_mappings))) {
      warning(paste("Region", region, "not found in chromosome_mappings. Skipping."))
      next
    }
    
    shared_reads <- seqExperiment@chromosome_mappings[[region]]$shared_reads_matrix
    keep_shared <- rowSums(shared_reads > 0) >= 2  
    shared_reads <- shared_reads[keep_shared, keep_shared]
    
    if (any(shared_reads != 0)) {
      if (method == "jaccard") {
        set_sizes <- diag(shared_reads)
        jaccard_matrix <- matrix(0, nrow = nrow(shared_reads), ncol = ncol(shared_reads), 
                                 dimnames = list(rownames(shared_reads), colnames(shared_reads)))
        for (i in seq_len(nrow(shared_reads))) {
          for (j in seq_len(ncol(shared_reads))) {
            union_size <- set_sizes[i] + set_sizes[j] - shared_reads[i, j]
            if (union_size > 0) {
              jaccard_matrix[i, j] <- shared_reads[i, j] / union_size
            }
          }
        }
        shared_reads <- jaccard_matrix
        dist_matrix <- as.dist(1 - jaccard_matrix / max(jaccard_matrix, na.rm = TRUE))
      } else {
        diag(shared_reads) <- 0
        dist_matrix <- as.dist(1 - shared_reads / max(shared_reads, na.rm = TRUE))
      }
      
      hc <- hclust(dist_matrix)
      dend <- as.dendrogram(hc)
      
      # set diagonal values to grey and order matrix
      diag(shared_reads) <- NA
      
      # define color mapping (white to red, grey for diagonal)
      col_fun <- colorRamp2(c(0, max(shared_reads, na.rm = TRUE)), c("white", "red"))
      
      # heatmap with dynamically adjusted text size
      heatmap_plot <- Heatmap(
        shared_reads, 
        name = ifelse(method == "jaccard", "Jaccard\nCoefficient", "Shared\nReads"), 
        col = col_fun, 
        cluster_rows = dend, 
        cluster_columns = dend, 
        show_row_dend = TRUE, 
        show_column_dend = TRUE, 
        column_title = paste("Shared Reads Heatmap for", region),
        row_names_side = "left",
        column_names_side = "top",
        na_col = "grey",  # grey color for diagonal
        height = unit(nrow(shared_reads) * 1, "cm"), 
        cell_fun = function(j, i, x, y, width, height, fill) {
          if (!is.na(shared_reads[i, j])) {
            value <- shared_reads[i, j]
            label <- ifelse(abs(value) >= 100000, format(value, scientific = TRUE, digits = 2), round(value, 3))
            
            # dynamically adjust font size based on cell width
            max_font_size <- min(12, width * 120, height * 120)  
            grid.text(label, x, y, gp = gpar(fontsize = max_font_size))          }
        }
      )
      draw(heatmap_plot, padding = unit(c(2, 2, 2, 10), "mm"))
    }
  }
})

#"findDedupIDs" performs coordinate-based deduplication of sequencing alignments, prioritizing read IDs with the highest number of mappings
findDedupIDs <- function(grObject) {
  # ensure the input is a valid GRanges object
  if (!inherits(grObject, "GRanges")) {
    stop("Input must be a GRanges object.")
  }
  
  cat("Step 1: Creating data table with essential information\n")
  read_info <- data.table(
    chrom = as.character(seqnames(grObject)),
    start = start(grObject),
    end = end(grObject),
    strand = as.character(strand(grObject)),
    read_id = names(grObject),
    index = seq_along(grObject)
  )
  
  cat("Step 2: Counting occurrences of each read_id\n")
  read_info[, count := .N, by = read_id]
  
  cat("Step 3: Ordering by genomic coordinates, read count, and read_id\n")
  setorder(read_info, chrom, start, end, strand, -count, read_id)
  
  cat("Step 4: Identifying blacklist indices while keeping the read with the highest count\n")
  blacklist_indices <- read_info[, {
    keep_index <- index[1]
    blacklist <- index[-1]
    list(blacklist = blacklist)
  }, by = .(chrom, start, end, strand)]$blacklist
  
  cat("Step 5: Flattening the list and removing NAs\n")
  blacklist_indices <- unlist(blacklist_indices, use.names = FALSE)
  blacklist_indices <- blacklist_indices[!is.na(blacklist_indices)]
  
  cat("Step 6: Finding all indices of blacklisted read IDs\n")
  extended_blacklist_indices <- read_info[index %in% blacklist_indices, index]
  
  cat("Step 7: Optimizing garbage collection\n")
  rm(read_info, blacklist_indices)
  gc()
  
  cat("Fraction of mappings removed after deduplication:", 
      length(extended_blacklist_indices) / length(grObject), "\n")
  
  return(extended_blacklist_indices)
}

#"sampleProcess" imports sequencing alignments, optionally deduplicates them, assigns read IDs to genomic region categories, identifies monomapping and bimapping reads, and stores the results in a "seqExperiment" object.
sampleProcess <- function(readPath, grRegions ,format="BED", rmDup=TRUE) {
  rest_regions <- c("TSS", "TES", "genebody", "intergenic")
  if (format=="BED") {  
    print("Importing BED")
    # Convert to GRanges
    gr_reads <- import(readPath, format="BED")
    mcols(gr_reads)$score <- NULL
    names(gr_reads) <- mcols(gr_reads)$name
    mcols(gr_reads)$name <- NULL}
  else if (format=="BAMPE") {  
    print("Importing BAM with Paired-End Reads")
    param <- ScanBamParam(flag = scanBamFlag(isPaired = TRUE, isProperPair = TRUE))
    bam <- readGAlignmentPairs(bamPath, param = param, use.names=TRUE)
    gr_reads <- granges(bam)
    rm(bam)}
  else if (format=="BAMSE") {  
    print("Importing BAM with Single-End Reads")
    param <- ScanBamParam(flag = scanBamFlag(isUnmappedQuery = FALSE))
    bam <- readGAlignments(bamPath, param = param, use.names=TRUE)   
    gr_reads <- granges(bam)
    rm(bam)}  
  else stop(format, " is not an accepted format")
  gc()
  # deduplicate if asked
  if (rmDup == TRUE) {
    print("Removing Duplicates")
    unique_before = length(unique(names(gr_reads)))
    gr_reads <- gr_reads[-findDedupIDs(gr_reads),]
    print(paste("Fraction reads removed after deduplication: ", 1 - length(unique(names(gr_reads))) / unique_before))
  }
  gc()
  
  #create read assignment matrix
  print("Assigning reads to regions")
  print("Step 1: Finding overlaps between reads and regions...")
  overlaps <- findOverlaps(gr_reads, grRegions)
  print(paste("Number of overlaps found:", length(overlaps)))
  
  print("Step 2: Extracting overlap details and calculating overlap widths...")
  query_hits <- queryHits(overlaps)
  subject_hits <- subjectHits(overlaps)
  overlap_widths <- width(pintersect(gr_reads[query_hits], grRegions[subject_hits]))
  read_lengths <- width(gr_reads[query_hits])
  
  print("Step 3: Filtering overlaps with more than 50% of read length...")
  valid_overlaps <- overlap_widths / read_lengths > 0.5
  query_hits <- query_hits[valid_overlaps]
  subject_hits <- subject_hits[valid_overlaps]
  print(paste("Number of valid overlaps:", sum(valid_overlaps)))
  
  print("Step 4: Preparing data for aggregation...")
  read_ids <- names(gr_reads)[query_hits]  # Read IDs
  region_names <- mcols(grRegions)$rname[subject_hits]  # Region names
  print("Read IDs and region names extracted.")
  
  print("Step 5: Aggregating counts of read-region pairs using data.table...")
  result_dt <- data.table(read_id = read_ids, region_name = region_names)[, .N, by = .(read_id, region_name)]
  print("Aggregation complete.")
  
  print("Step 6: Creating the sparse read assignment matrix...")
  unique_read_ids <- unique(names(gr_reads))
  unique_region_names <- unique(mcols(grRegions)$rname)
  
  # Create a sparse matrix
  ra_matrix <- sparseMatrix(
    i = match(result_dt$read_id, unique_read_ids),#read_id_indices,
    j = match(result_dt$region_name, unique_region_names),#region_name_indices,
    x = result_dt$N,
    dims = c(length(unique_read_ids), length(unique_region_names)),
    dimnames = list(unique_read_ids, unique_region_names)
  )
  
  print("Sparse counts matrix created.")
  rm(overlaps, overlap_widths,query_hits,subject_hits,valid_overlaps,read_lengths,result_dt)
  gc()
  #count
  print("Counting")

  # compute the number of regions each read maps to (non-zero entries per row)
  print("Computing the number of regions each read maps to (non-zero entries per row)")
  regions_per_read <- rowSums(ra_matrix > 0)
  # compute mapping statistics 
  print("Computing mapping statistics")
  
  mapping_stats <- table(regions_per_read)
  # identify rows mapping to exactly one region
  print("Identifying rows mapping to exactly one region")
  region_counts <- colSums((ra_matrix > 0) * (regions_per_read == 1))
  
  print("Collecting reads assigned to each region, excluding the rest of the genome")
  
  region_reads <- lapply(seq_len(ncol(ra_matrix)), function(i) {
    # skip the "rest" region if it exists
    if (colnames(ra_matrix)[i] %in% rest_regions) return(NULL)
    # select reads mapped to the current region
    rindices <- which(ra_matrix[, i] > 0)
    
    # get corresponding read IDs from ra_matrix
    rids <- rownames(ra_matrix)[rindices]
    
    # ensure reads map exclusively to one region
    umr_ids <- rids[rowSums(ra_matrix[rids, , drop = FALSE] > 0) == 1]
    
    # return the corresponding GRanges objects
    gr_reads[names(gr_reads) %in% umr_ids]
  })
  
  # remove any NULL elements and assign names
  region_reads <- region_reads[!sapply(region_reads, is.null)]
  names(region_reads) <- colnames(ra_matrix)[!colnames(ra_matrix) %in% c("TSS","TES","genebody","intergenic")]
  
  
  # collapse the "rest" regions and prepare for pair processing
  rest_indices <- which(colnames(ra_matrix) %in% rest_regions)
  active_indices <- setdiff(seq_len(ncol(ra_matrix)), rest_indices)
  
  # create the new collapsed column for "rest"
  collapsed_rest_counts <- rowSums(ra_matrix[, rest_indices, drop = FALSE])
  
  # update ra_matrix to add the "rest" category
  ra_matrix <- cbind(ra_matrix[, active_indices, drop = FALSE], rest = collapsed_rest_counts)
  
  # subset ra_matrix to include only bimapping reads
  ra_matrix <- ra_matrix[rowSums(ra_matrix != 0) == 2,]
  
  # update the valid column names for combinations
  valid_region_names <- colnames(ra_matrix)
  region_pairs <- combn(seq_len(ncol(ra_matrix)), 2)
  
  print("Collecting reads mapped to each bimapping region pair...")
  
  bimapping_reads <- lapply(seq_len(ncol(region_pairs)), function(i) {
    pair <- region_pairs[, i]
    region1_name <- valid_region_names[pair[1]]
    region2_name <- valid_region_names[pair[2]]
    
    # skip pairs where both regions belong to "rest"
    if (all(c(region1_name, region2_name) == "rest")) return(NULL)
    
    # identify row indices of read IDs assigned to both region categories
    rindices <- which(ra_matrix[, pair[1]] > 0 & ra_matrix[, pair[2]] > 0)
    # extract read IDs for the selected indices
    rids <- rownames(ra_matrix)[rindices]
    
    # separate reads mapped to each region
    reg_reads <- gr_reads[names(gr_reads) %in% rids]
    
    return(reg_reads)
  })
  
  # assign names to bimapping reads
  names(bimapping_reads) <- apply(region_pairs, 2, function(pair) paste(valid_region_names[pair[1]], "&", valid_region_names[pair[2]]))
  
  # Count distinct read IDs assigned to each region pair
  bimapping_counts <- sapply(bimapping_reads, function(x) length(unique(names(x))))
  
  print("Bimapping reads collection complete.")
  
  rm(ra_matrix, gr_reads,regions_per_read)
  gc()
  
  # Return results as a list
  return(create_seqExperiment(
    regionCounts = region_counts,
    mappingStats = mapping_stats,
    bimappingCounts = bimapping_counts,
    regionReads = region_reads,
    bimappingReads = bimapping_reads)
  )
}

# defines a custom "show()" method for objects of class "seqExperiment", controlling how they are displayed in the R consol
setMethod("show", "seqExperiment", function(object) {
  cat("seqExperiment Object:\n")
  cat("Number of regions with unique counts:", length(object@region_counts), "\n")
  cat("Mapping statistics summary:\n")
  print(object@mapping_stats)
  cat("Bimapping statistics summary:\n")
  print(object@bimapping_counts)
  cat("Number of regions with assigned reads:", length(object@region_reads), "\n")
})

# defines a new S4 class called "seqExperimentList" to store multiple sequencing experiments together with their associated metadata
setClass(
  "seqExperimentList",
  slots = list(
    experiments = "list",
    metadata="data.frame"
  ),
  validity = function(object) {
    # ensure all elements are of class seqExperiment
    if (!all(sapply(object@experiments, function(x) inherits(x, "seqExperiment")))) {
      return("All elements of the list must be of class seqExperiment.")
    }
    TRUE
  }
)

# constructor function for the "seqExperimentList" S4 class
create_seqExperimentList <- function(experiments, metadata) {
  # ensure input is a list of seqExperiment objects
  if (!is.list(experiments) || !all(sapply(experiments, function(x) inherits(x, "seqExperiment")))) {
    stop("experiments must be a list of seqExperiment objects.")
  }
  
  new("seqExperimentList", experiments = experiments, metadata = metadata)
}

#defines a custom "names()" method for objects of class "seqExperimentList"
setMethod("names", "seqExperimentList", function(x) {
  return(names(x@experiments))
})

# defines a custom "c()" method to concatenate multiple "seqExperimentList" objects into a single object, combining both experiments and their associated metadata
setMethod("c", "seqExperimentList", function(x, ...) {
  # combine experiments (list) from all the input "seqExperimentList" objects
  all_experiments <- c(x@experiments, unlist(lapply(list(...), function(y) y@experiments), recursive = FALSE))
  
  # combine metadata (data frames), ensuring row names are unique
  all_metadata <- do.call(rbind, lapply(list(x, ...), function(y) y@metadata))
  
  # return a new "seqExperimentList" object with combined experiments and metadata
  new("seqExperimentList", experiments = all_experiments, metadata = all_metadata)
})

# defines a custom "names<-" replacement method for objects of class "seqExperimentList", allowing users to rename experiments while simultaneously updating their metadata
setReplaceMethod("names", "seqExperimentList", 
                 function(x, value) {
                   # ensure the length of value matches the length of experiments and metadata
                   if (length(value) != length(x@experiments) || length(value) != nrow(x@metadata)) {
                     stop("The length of 'value' must match the number of experiments and metadata entries.")
                   }
                   
                   # assign the names to both experiments and metadata slots
                   names(x@experiments) <- value
                   x@metadata$Name <- value
                   
                   # return the modified object
                   return(x)
                 })

# defines a custom "[[" extraction method for objects of class "seqExperimentList", allowing users to access individual sequencing experiments directly
setMethod("[[", "seqExperimentList", function(x, i) {
  # extract the seqExperiment object at index i
  return(x@experiments[[i]])
})

# defines a custom "[[<-" replacement method for objects of class "seqExperimentList", allowing users to replace an existing sequencing experiment
setMethod("[[<-", "seqExperimentList", function(x, i, value) {
  if (is.numeric(i) & ! (i %in% 1:length(x@experiments))) {
    stop(paste("Error: Index", i, "does not exist in seqExperimentList. Cannot add new elements."))
  } else if (is.character(i) & !(i %in% names(x@experiments))) {
    stop(paste("Error: Experiment", i, "does not exist in seqExperimentList. Cannot add new elements."))
  }
  x@experiments[[i]] <- value
  return(x)
})

# defines a custom "$" extraction method for objects of class "seqExperimentList", allowing direct access to individual experiments by name
setMethod("$", "seqExperimentList", function(x, name) {
  return(x@experiments[[name]])
})

# defines a custom "$<-" replacement method for objects of class "seqExperimentList", allowing users to replace an existing sequencing experiment by name
setMethod("$<-", "seqExperimentList", function(x, name, value) {
  # Check if the experiment name exists
  if (!(name %in% names(x@experiments))) {
    stop(paste("Error: Experiment", name, "does not exist in seqExperimentList. Cannot add new elements."))
  }
  
  # Update the seqExperiment object at index i with the provided value
  x@experiments[[name]] <- value
  return(x)
})

# defines a custom "[" subsetting method for objects of class "seqExperimentList", allowing users to select one or multiple experiments while retaining their associated metadata
setMethod("[", "seqExperimentList", 
          function(x, i, j, drop = FALSE) {
            # Check if the indices are numeric or character
            if (is.numeric(i)) {
              # If numeric, subset by index
              new_experiments <- x@experiments[i]
              new_metadata <- x@metadata[i,]
            } else if (is.character(i)) {
              # If character, subset by name (matching names in metadata)
              new_experiments <- x@experiments[match(i, names(x@experiments))]
              new_metadata <- x@metadata[match(i, x@metadata$Name),]
            } else {
              stop("Index must be numeric or character.")
            }
            
            # Return a new seqExperimentList object with the subsetted values
            new("seqExperimentList", experiments = new_experiments, metadata = new_metadata)
          })

# defines a custom "lapply()" method for objects of class "seqExperimentList", allowing users to apply a function to every sequencing experiment in the collection
setMethod("lapply", "seqExperimentList", function(X, FUN, ...) {
  lapply(slot(X, "experiments"), FUN, ...)  # replace "experiments" with actual slot
})

# function automatically processes multiple sequencing samples from an input table and creates a "seqExperimentList" object containing all processed experiments and their metadata
create_seqExperimentListFromTable <- function(inputTable, grRegions) {
  # check required columns
  required_cols <- c("Name", "Path", "Format", "removeDuplicates")
  if (!all(required_cols %in% colnames(inputTable))) {
    stop(paste("Input table must contain the following columns:", paste(required_cols, collapse = ", ")))
  }
  
  # check if all files exist
  missing_files <- inputTable$Path[!file.exists(inputTable$Path)]
  if (length(missing_files) > 0) {
    stop(paste("The following files are missing:", paste(missing_files, collapse = ", ")))
  }
  
  # create "seqExperiment" objects for each row
  experiments <- lapply(seq_len(nrow(inputTable)), function(i) {
    row <- inputTable[i, ]
    
    cat("Processing experiment:", row$Name, "\n")
    
    # generate the GRanges for a sample process
    sampleProcess(
      readPath = row$Path,
      grRegions = grRegions, 
      format = row$Format,
      rmDup = as.logical(row$removeDuplicates)
    )
    
  })
  names(experiments) <- inputTable$Name
  
  # return a "seqExperimentList" object
  create_seqExperimentList(experiments, inputTable)
}

#calculates chromosome-level mapping statistics from a GRanges object, distinguishing read IDs mapping exclusively to one chromosome from those mapping to multiple chromosomes
computeChromosomeMappingStats <- function(grReads) {
  # extract read IDs and chromosome information
  reads_dt <- data.table(
    read_id = names(grReads),
    seqnames = as.character(seqnames(grReads))
  )
  
  # remove duplicate entries for the same (read_id, seqname)
  reads_dt <- unique(reads_dt)
  
  # count the number of distinct chromosomes each read maps to
  read_chromosome_counts <- reads_dt[, .N, by = read_id]
  
  # create a named vector for chromosome mapping statistics
  mapping_stats <- table(read_chromosome_counts$N)
  multi_chromosome_percentage <- sum(mapping_stats[names(mapping_stats) != "1"])/sum(mapping_stats) * 100
  
  # count exclusive and shared reads per chromosome
  single_chromosome_reads <- reads_dt[read_id %in% read_chromosome_counts[N == 1]$read_id]
  unique_counts <- single_chromosome_reads[, .N, by = seqnames]
  setnames(unique_counts, c("seqnames", "count"))
  
  # count multi-chromosome mapping reads
  multi_chromosome_reads <- reads_dt[read_id %in% read_chromosome_counts[N > 1]$read_id]
  shared_read_counts <- multi_chromosome_reads[, .N, by = seqnames]
  setnames(shared_read_counts, c("seqnames", "count"))
  
  # merge exclusive and shared counts, filling missing values with 0
  chromosome_counts <- merge(
    unique_counts, 
    shared_read_counts, 
    by = "seqnames", 
    all = TRUE
  )
  setnafill(chromosome_counts, fill = 0, cols = c("count.x", "count.y"))
  setnames(chromosome_counts, c("seqnames", "Unique", "Shared"))
  chromosome_counts <- as.data.frame(chromosome_counts)
  
  # Generate the shared read matrix between chromosomes more efficiently
  # Create an incidence matrix for reads and chromosomes using a fast table
  incidence_table <- table(reads_dt$read_id, reads_dt$seqnames)
  shared_reads_matrix <- crossprod(incidence_table)
  
  # identify reads that map to exactly two chromosomes
  two_chromosome_reads <- multi_chromosome_reads[read_id %in% read_chromosome_counts[N == 2]$read_id]
  
  # generate a data.table for the pairs of chromosomes
  pair_counts <- two_chromosome_reads[, .(pair = paste(sort(seqnames), collapse = " & ")), by = read_id]
  
  # count the number of reads mapping to each pair of chromosomes efficiently
  bimapping_counts <- pair_counts[, .N, by = pair]
  bimapping_counts <- setNames(bimapping_counts$N, bimapping_counts$pair)
  
  # clean up to optimize memory usage
  rm(reads_dt, grReads, incidence_table)
  gc()
  
  # return the results in a structured format
  return(list(
    chromosome_counts = chromosome_counts,
    mapping_stats = mapping_stats,
    bimapping_counts = bimapping_counts,
    multi_chromosome_percentage = multi_chromosome_percentage,
    shared_reads_matrix = shared_reads_matrix
  ))
}

#defines an S4 generic "computeChromosomeMappings" function
setGeneric("computeChromosomeMappings", function(seqExperiment) {
  standardGeneric("computeChromosomeMappings")
})

#defines the implementation of "computeChromosomeMappings()" for objects of class "seqExperiment": computes chromosome-level mapping statistics for each region category and stores the results in the corresponding slot
setMethod("computeChromosomeMappings", "seqExperiment",
          function(seqExperiment) {
            # check if computeChromosomeMappingStats exists
            if (!exists("computeChromosomeMappingStats")) {
              stop("computeChromosomeMappingStats function is not defined.")
            }
            
            # initialize the list for chromosome mappings
            chromosome_mappings <- list()
            
            # apply computeChromosomeMappingStats on each element of the region_reads list
            for (region in names(seqExperiment@region_reads)) {
              reads <- seqExperiment@region_reads[[region]]
              
              # print real-time progress
              cat("Processing region", region, "of", length(seqExperiment@region_reads), "\n")
              
              # compute and store chromosome mapping stats
              chromosome_mappings[[region]] <- computeChromosomeMappingStats(reads)
            }            
            # update the chromosome_mappings slot
            seqExperiment@chromosome_mappings <- chromosome_mappings
            
            # return the updated object
            return(seqExperiment)
          })

# defines an S4 generic function called "computeAllChromosomeMappings"
setGeneric("computeAllChromosomeMappings", function(seqExperimentList) {
  standardGeneric("computeAllChromosomeMappings")
})

# defines the implementation of "computeAllChromosomeMappings()" for objects of class "seqExperimentList": computes chromosome-level mapping statistics for all sequencing experiments in the collection
setMethod("computeAllChromosomeMappings", "seqExperimentList", function(seqExperimentList) {
  # check that each element in the list is a "seqExperiment" object
  if (any(!sapply(seqExperimentList@experiments, inherits, "seqExperiment"))) {
    stop("All elements in the list must be seqExperiment objects.")
  }
  
  # iterate over each "seqExperiment" object in the list
  for (name in names(seqExperimentList)) {
    print(paste("Computing chromosome mappings for seqExperiment", name))
    
    # update the chromosome mappings using the updateChromosomeMappings method
    seqExperimentList[[name]] <- computeChromosomeMappings(seqExperimentList[[name]])
  }
  
  # return the updated list of "seqExperiment" objects
  return(seqExperimentList)
})

#generates a heatmap of pairwise sample comparisons, displaying either log2 fold changes with statistical significance annotations or scaled CPM values
plotSamplePairsHeatmap <- function(sampleComparisons, PCut = 0.05, log2fcCut = 0.58, useAdjP = TRUE, valueLimit = 3, contrastSplit = NULL, plotCPM = FALSE) {
  combined_annotations <- NULL
  if (plotCPM) {
    plot_name <- "Scaled Log2(CPM+1)"
    # use the full CPM matrix
    all_regions <- rownames(sampleComparisons$CPM_matrix)
    value_matrix <- log2(sampleComparisons$CPM_matrix + 1)
    # for CPM, we scale across samples
    if (ncol(value_matrix) == 2) {
      value_matrix <- scale(t(value_matrix), scale = FALSE)
    } else {
      value_matrix <- scale(t(value_matrix))
    } 
    
  } else {
    plot_name <- "Log2(FC)"
    # extract comparisons for log2FC
    comparisons <- sampleComparisons$comparisons
    value_matrices <- list()
    significance_annotations <- list()
    
    for (comparison_name in names(comparisons)) {
      df <- comparisons[[comparison_name]]
      value_matrices[[comparison_name]] <- setNames(df$log2FC, df$Region)
      
      # determine significance annotations
      p_values <- if (useAdjP) df$adj_p_value else df$p_value
      significance_annotations[[comparison_name]] <- setNames(
        ifelse(p_values < PCut & abs(df$log2FC) > log2fcCut, "*", ""),
        df$Region
      )
    }
    
    # get all unique regions from log2FC comparisons
    all_regions <- unique(unlist(lapply(value_matrices, names)))
    
    # align log2FC values into a matrix
    value_matrix <- do.call(rbind, lapply(value_matrices, function(vec) {
      aligned <- setNames(rep(NA, length(all_regions)), all_regions)
      aligned[names(vec)] <- vec
      return(aligned)
    }))
    rownames(value_matrix) <- names(value_matrices)
    
    # align significance annotations
    combined_annotations <- do.call(rbind, lapply(significance_annotations, function(vec) {
      aligned <- setNames(rep("", length(all_regions)), all_regions)
      aligned[names(vec)] <- vec
      return(aligned)
    }))
    rownames(combined_annotations) <- names(significance_annotations)
    
  }
  colors <- colorRamp2(c(-valueLimit, 0, valueLimit), c("blue", "white", "red"))
  
  # set row clustering and splitting conditions
  cluster_rows <- plotCPM  # cluster rows only for log CPM
  row_split <- if (!plotCPM) contrastSplit else NULL  # split rows only for log2FC
  
  nona_value_matrix <- value_matrix
  nona_value_matrix[is.na(nona_value_matrix)] <- 0
  
  # plot the heatmap
  heatmap_plot <- Heatmap(
    nona_value_matrix,
    height = unit(nrow(nona_value_matrix) * 1, "cm"), 
    name = plot_name,
    col = colors,
    column_names_rot = 60,
    show_column_names = TRUE,
    show_row_names = TRUE,
    cluster_rows = cluster_rows,  # cluster rows only for log CPM
    row_split = row_split,  # split rows only for log2FC
    column_names_gp = gpar(fontsize = pmax(8, pmin(12, 500 / ncol(value_matrix)))),
    heatmap_legend_param = list(
      title = plot_name,
      at = c(-valueLimit, 0, valueLimit),
      labels = c(paste0("-",valueLimit), "0", paste0("+", valueLimit)),
      direction = "horizontal"
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (is.na(value_matrix[i, j])) {
        grid.rect(x, y, width, height, gp = gpar(fill = "gray", col = NA))
      }
      if (!plotCPM) {
        grid.text(combined_annotations[i, j], x, y)
      }
    }
  )
  
  heatmap_plot <- draw(heatmap_plot, heatmap_legend_side = "bottom", padding = unit(c(2, ifelse(ncol(nona_value_matrix) > 20 , 20, 12), 2, 10), "mm"))
  
  return(heatmap_plot)
}

# "plotChromRepSamplePairsHeatmap()" generates a heatmap of chromosome- or repeat-level sample comparisons, displaying unscaled log2FC or log2(CPM+1) values for a user-selected region category
plotChromRepSamplePairsHeatmap <- function(chromComparison, PCut = 0.05, log2fcCut = 0.58, useAdjP = TRUE, valueLimit = 3, valueScaledLimit = 3 , contrastSplit = NULL, plotCPM = FALSE) {
  log2fc_signif <- NULL
  region_type <- chromComparison$region_type
  
  if (plotCPM) {
    # calculate log2(CPM+1)
    value_matrix <- t(log2(chromComparison$CPM_matrix + 1))
    
    # column-scale (z-score across samples)
    if (ncol(chromComparison$CPM_matrix)==2) {
      scaled_matrix <- scale(value_matrix, scale=FALSE)
    } else {
      scaled_matrix <- scale(value_matrix)
    }
    value_colors <- colorRamp2(c(0, valueLimit), c("white", "red"))
  } else {
    # extract log2FC comparisons
    comparisons <- chromComparison$comparisons
    
    all_names <- unique(unlist(lapply(comparisons, function(df) df$Region)))
    
    extract_log2fc <- function(comparisons, all_names) {
      do.call(rbind, lapply(comparisons, function(df) {
        aligned <- setNames(rep(NA, length(all_names)), all_names)
        aligned[df$Region] <- df$log2FC
        return(aligned)
      }))
    }
    
    extract_significance <- function(comparisons, all_names) {
      do.call(rbind, lapply(comparisons, function(df) {
        aligned <- setNames(rep("", length(all_names)), all_names)
        p_values <- if (useAdjP) df$adj_p_value else df$p_value
        significant <- (p_values < PCut) & (abs(df$log2FC) > log2fcCut)
        aligned[df$Region[significant]] <- "*"
        return(aligned)
      }))
    }
    
    value_matrix <- extract_log2fc(comparisons, all_names)
    
    log2fc_signif <- extract_significance(comparisons, all_names)
    scaled_matrix <- t(scale(t(value_matrix)))
    value_colors <- colorRamp2(c(-valueLimit, 0, valueLimit), c("blue", "white", "red"))
  }
  
  # define colors for the heatmap using local and global limits
  scaled_colors <- colorRamp2(c(-valueScaledLimit, 0, valueScaledLimit), c("yellow", "white", "purple"))
  
  # replace NAs with 0 for clustering but keep track of them for display
  nona_scaled <- scaled_matrix
  nona_scaled[is.na(nona_scaled)] <- 0
  
  nona_value <- value_matrix
  nona_value[is.na(nona_value)] <- 0
  row_split <- if (!plotCPM) contrastSplit else NULL  # split rows only for log2FC
  
  scaled_HM <- Heatmap(
    nona_scaled,
    height = unit(nrow(nona_scaled) * 1, "cm"), 
    row_title = "Scaled",
    col = scaled_colors,
    cluster_rows = plotCPM,  # cluster only for CPM heatmap
    column_names_rot = 60,
    show_column_names = TRUE,
    show_row_names = TRUE,
    row_split = row_split,  # split heatmap rows if provided
    column_names_gp = gpar(fontsize = pmax(8, pmin(12, 500 / ncol(nona_scaled)))),
    heatmap_legend_param = list(
      title = if (plotCPM) "Scaled Log2(CPM+1)" else "Scaled Log2(FC)",
      at = c(-valueScaledLimit, 0, valueScaledLimit),
      labels = c(paste0("-", valueScaledLimit), "0", paste0("+", valueScaledLimit)),
      direction = "horizontal"
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (!plotCPM && is.na(scaled_matrix[i, j])) {
        grid.rect(x, y, width, height, gp = gpar(fill = "gray", col = NA))
      }
    }
  )
  
  value_HM <- Heatmap(
    nona_value,
    height = unit(nrow(nona_value) * 1, "cm"), 
    row_title = NULL,
    col = value_colors,
    cluster_rows = plotCPM,  # cluster only for CPM heatmap
    column_names_rot = 60,
    show_column_names = TRUE,
    show_row_names = TRUE,
    row_split = row_split,  # split heatmap rows if provided
    column_names_gp = gpar(fontsize = pmax(8, pmin(12, 500 / ncol(nona_value)))),
    heatmap_legend_param = list(
      title = if (plotCPM) "Log2(CPM+1)" else "Log2(FC)",
      at = if (plotCPM)  c(0, valueLimit) else  c(-valueLimit, 0, valueLimit),
      labels = if (plotCPM)  c("0", paste0("+", valueLimit)) else  c(paste0("-", valueLimit), "0", paste0("+", valueLimit)),
      direction = "horizontal"
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (!plotCPM && is.na(value_matrix[i, j])) {
        grid.rect(x, y, width, height, gp = gpar(fill = "gray", col = NA))
      }
      if (!plotCPM) {
        grid.text(log2fc_signif[i, j], x, y)
      }
    }
  )
  
  HM_list <- value_HM
  heatmap_plot <- draw(HM_list,
                       column_title = paste("Region Type:", region_type),
                       column_title_gp = gpar(fontsize = 14, fontface = "bold"),
                       merge_legend = TRUE,
                       heatmap_legend_side = "bottom", padding = unit(c(2, 10, 2, 10), "mm"))
  
  return(heatmap_plot)
}

chisquareCompare <- function(testSample, refSample, CPMMatrix, countMatrix, totalCounts, ...) {
  # extract CPM values
  test_CPM <- CPMMatrix[, testSample]
  ref_CPM <- CPMMatrix[, refSample]
  
  # extract raw counts
  testCounts <- countMatrix[, testSample]
  refCounts <- countMatrix[, refSample]
  
  # filter valid regions (to avoid log2(0) issues)
  valid_indices <- (testCounts > 4) | (refCounts > 4)
  valid_regions <- rownames(countMatrix)[valid_indices]
  
  # compute log2 fold-change
  log2fc <- log2((test_CPM[valid_indices] + 1) / (ref_CPM[valid_indices] + 1))
  
  # perform Chi-Square test for valid regions
  p_values <- sapply(which(valid_indices), function(i) {
    contingency_table <- matrix(
      c(testCounts[i], refCounts[i], 
        totalCounts[testSample] - testCounts[i], totalCounts[refSample] - refCounts[i]),
      nrow = 2, byrow = TRUE
    )
    chisq.test(contingency_table, ...)$p.value
  })
  
  # adjust p-values
  adjusted_p_values <- p.adjust(p_values, method = "BH")
  
  # create a dataframe with all results
  result_df <- data.frame(
    Region = valid_regions,
    log2FC = log2fc,
    CPM_test = test_CPM[valid_indices],
    CPM_ref = ref_CPM[valid_indices],
    p_value = p_values,
    adj_p_value = adjusted_p_values,
    stringsAsFactors = FALSE
  )
  
  return(result_df)
}

#defines an S4 generic "compareSamplePairs" function 
setGeneric("compareSamplePairs", function(seqExperimentList, testList, refList, useBimapping = FALSE) {
  standardGeneric("compareSamplePairs")
})

#"compareSamplePairs" performs pairwise differential enrichment analysis between individual sequencing samples, using CPM normalization and a chi-square test, optionally including bimapping counts
setMethod("compareSamplePairs", "seqExperimentList", function(seqExperimentList, testList, refList, useBimapping = FALSE) {
  # step 1: collect all unique sample names
  all_samples <- unique(c(testList, refList))
  
  # step 2: construct Count Matrix
  all_counts <- list()
  for (sample in all_samples) {
    region_counts <- seqExperimentList[[sample]]@region_counts
    if (useBimapping) {
      bimapping_counts <- seqExperimentList[[sample]]@bimapping_counts
      region_counts <- c(region_counts, bimapping_counts)
    }
    all_counts[[sample]] <- region_counts
  }
  
  # get all regions across samples
  all_regions <- unique(unlist(lapply(all_counts, names)))
  
  # align counts for all samples
  count_matrix <- sapply(all_counts, function(counts) {
    aligned_counts <- setNames(rep(0, length(all_regions)), all_regions)
    aligned_counts[names(counts)] <- counts
    return(aligned_counts)
  })
  
  rownames(count_matrix) <- all_regions
  total_counts <- colSums(count_matrix)
  
  # step 3: compute CPM Matrix
  CPM_matrix <- sweep(count_matrix, 2, total_counts, FUN = "/") * 1e6
  
  # step 4: perform all comparisons
  comparison_results <- list()
  
  for (i in seq_along(testList)) {
    test_sample <- testList[i]
    ref_sample <- refList[i]
    
    comparison_df <- chisquareCompare(test_sample, ref_sample, CPM_matrix, count_matrix, total_counts)
    comparison_string <- paste0(test_sample, "_vs_", ref_sample)
    
    # store results
    comparison_results[[comparison_string]] <- comparison_df
  }
  
  return(list(
    comparisons = comparison_results,  # Now a list of data frames,
    CPM_matrix = CPM_matrix[rowSums(CPM_matrix) > 0,]
  ))
  
})

#defines an S4 generic "compareChromSamplePairs" function
setGeneric(
  "compareChromSamplePairs",
  function(seqExperimentList, testList, refList, regionType, useBimapping = FALSE) {
    standardGeneric("compareChromSamplePairs")
  }
)

#"compareChromSamplePairs()" performs chromosome-level differential enrichment analysis between individual sequencing samples within a selected region category, using CPM normalization and chi-square tests
setMethod(
  "compareChromSamplePairs",
  "seqExperimentList",
  function(seqExperimentList, testList, refList, regionType, useBimapping = FALSE) {
    if (!regionType %in% names(seqExperimentList[[1]]@chromosome_mappings) ) {
      message(cat("No",regionType, "region found"))
      return(NULL)
    }
    # check if lengths are unequal and create all-vs-all comparison pairs if necessary
    comparison_pairs <- if (length(testList) != length(refList)) {
      expand.grid(test = testList, ref = refList, stringsAsFactors = FALSE)
    } else {
      data.frame(test = testList, ref = refList)
    }
    
    # step 1: collect all unique sample names
    all_samples <- unique(c(testList, refList))
    
    # step 2: construct count matrix
    all_counts <- list()
    total_counts <- c()
    for (sample in all_samples) {
      region_counts <- seqExperimentList[[sample]]@chromosome_mappings[[regionType]]$chromosome_counts$Unique
      names(region_counts) <- seqExperimentList[[sample]]@chromosome_mappings[[regionType]]$chromosome_counts$seqnames
      if (useBimapping) {
        bimapping_counts <- seqExperimentList[[sample]]@chromosome_mappings[[regionType]]$bimapping_counts
        region_counts <- c(region_counts, bimapping_counts)
        total_counts <- c(total_counts, sum(seqExperimentList[[sample]]@region_counts) + sum(seqExperimentList[[sample]]@bimapping_counts))
      }
      else {
        total_counts <- c(total_counts, sum(seqExperimentList[[sample]]@region_counts))
      }
      
      all_counts[[sample]] <- region_counts
      
    }
    names(total_counts) <- all_samples
    # get all regions across samples
    all_regions <- unique(unlist(lapply(all_counts, names)))
    
    # align counts for all samples
    count_matrix <- sapply(all_counts, function(counts) {
      aligned_counts <- setNames(rep(0, length(all_regions)), all_regions)
      aligned_counts[names(counts)] <- counts
      return(aligned_counts)
    })
    rownames(count_matrix) <- all_regions
    total_counts <- total_counts[colnames(count_matrix)]
    
    # step 3: compute CPM matrix
    CPM_matrix <- sweep(count_matrix, 2, total_counts, FUN = "/") * 1e6
    
    # step 4: perform all comparisons
    comparison_results <- list()
    
    for (i in seq_along(testList)) {
      test_sample <- testList[i]
      ref_sample <- refList[i]
      comparison_string <- paste0(test_sample, "_vs_", ref_sample)
      
      comparison_df <- chisquareCompare(test_sample, ref_sample, CPM_matrix, count_matrix, total_counts)
      
      # store results
      comparison_results[[comparison_string]] <- comparison_df
      
    }
    
    return(list(
      region_type = regionType,
      CPM_matrix = CPM_matrix[rowSums(CPM_matrix) > 0, ],
      comparisons = comparison_results  
      
    ))
    
  })

#p"lotSampleGroupsHeatmap()" generates a heatmap of differential enrichment results between groups of sequencing samples, displaying either scaled normalized counts or log2 fold changes with statistical significance annotations
plotSampleGroupsHeatmap <- function(groupsComparisons, PCut = 0.05, log2fcCut = 0.58, useAdjP = TRUE, contrastSplit = NULL, valueLimit = 3, plotCPM = FALSE) {
  significance_matrix <- NULL  
  if (plotCPM) {
    # use the full CPM matrix
    value_matrix <- groupsComparisons$normcount_matrix
    value_matrix <- scale(t(value_matrix))  # scale across samples
    all_regions <- rownames(value_matrix)
  } else {
    
    # extract unique regions and contrasts
    contrast_order <- names(groupsComparisons$comparisons)
    unique_regions <- unique(unlist(lapply(groupsComparisons$comparisons, function(res) res$Region)))
    
    # initialize logFC and significance matrices
    value_matrix <- matrix(NA, nrow = length(contrast_order), ncol = length(unique_regions))
    rownames(value_matrix) <- contrast_order
    colnames(value_matrix) <- unique_regions
    
    significance_matrix <- matrix("", nrow = length(contrast_order), ncol = length(unique_regions))
    rownames(significance_matrix) <- contrast_order
    colnames(significance_matrix) <- unique_regions
    
    # populate matrices
    for (i in seq_along(contrast_order)) {
      comparison_name <- contrast_order[i]
      contrast_results <- groupsComparisons$comparisons[[comparison_name]]
      
      for (region in unique_regions) {
        if (region %in% contrast_results$Region) {
          value_matrix[comparison_name, region] <- contrast_results$logFC[contrast_results$Region == region]
          
          # determine significance
          p_val <- if (useAdjP) {
            contrast_results$adj.P.Val[contrast_results$Region == region]
          } else {
            contrast_results$P.Value[contrast_results$Region == region]
          }
          
          logFC_val <- contrast_results$logFC[contrast_results$Region == region]
          
          if (length(p_val) == 1 && !is.na(p_val) && p_val < PCut && abs(logFC_val) > log2fcCut) {
            significance_matrix[comparison_name, region] <- "*"
          }
        }
      }
    }
  }
  cluster_rows <- plotCPM  # cluster rows only for log CPM
  row_split <- if (!plotCPM) contrastSplit else NULL  # split rows only for log2FC
  
  nona_value_matrix <- value_matrix
  nona_value_matrix[is.na(nona_value_matrix)] <- 0
  
  colors <- colorRamp2(c(-valueLimit, 0, valueLimit), c("blue", "white", "red"))
  
  # plot the heatmap
  heatmap_plot <- Heatmap(
    nona_value_matrix,
    height = unit(nrow(nona_value_matrix) * 1, "cm"), 
    name = if (plotCPM) "Scaled Norm Counts" else "Log2FC",
    col = colors,
    show_column_names = TRUE,
    show_row_names = TRUE,
    cluster_rows = cluster_rows,  # cluster rows only for log CPM
    row_split = row_split,  # split rows only for log2FC
    column_names_rot = 60,
    column_names_gp = gpar(fontsize = pmax(8, pmin(12, 720 / ncol(value_matrix)))),
    heatmap_legend_param = list(
      title = if (plotCPM) "Scaled Norm Counts" else "Log2FC",
      at = c(-valueLimit, 0, valueLimit),
      labels = c(paste0("-", valueLimit), "0", paste0("+", valueLimit)),
      direction = "horizontal"
    ),
    cell_fun = function(j, i, x, y, width, height, fill) {
      if (is.na(value_matrix[i, j])) {
        grid.rect(x, y, width, height, gp = gpar(fill = "gray", col = NA))
      }
      if (!plotCPM) {
        grid.text(significance_matrix[i, j], x, y)
      }
    }
  )
  
  heatmap_plot <- draw(heatmap_plot, heatmap_legend_side = "bottom", padding = unit(c(2, ifelse(ncol(nona_value_matrix) > 20, 20, 12), 2, 10), "mm"))
  
  return(heatmap_plot)
}

#defines an S4 generic "compareSampleGroups" function
setGeneric("compareSampleGroups", function(seqExperimentList, conditionColumn, testCondition, referenceCondition, testControl = NULL, referenceControl = NULL, covariateColumn = NULL, useBimapping = FALSE) {
  standardGeneric("compareSampleGroups")
})

#"compareSampleGroups" performs differential enrichment analysis between groups of sequencing samples using limma-voom, accounting for replicate variability and optionally including covariates, bimapping counts and ratio-of-ratios comparisons
setMethod("compareSampleGroups", "seqExperimentList", function(seqExperimentList, conditionColumn, testCondition, referenceCondition, testControl = NULL, referenceControl = NULL, covariateColumn = NULL, useBimapping = FALSE) {
  ror_flag = FALSE
  
  # ensure that testControl and referenceControl are both NULL or not NULL
  if (!is.null(testControl) & !is.null(referenceControl)) {
    ror_flag = TRUE
  }
  else if (!is.null(testControl) | !is.null(referenceControl)) {
    stop(paste("testControl and referenceControl should be both not NULL or both NULL"))
  }
  
  # extract sample names and metadata
  sample_names <- names(seqExperimentList)
  metadata <- seqExperimentList@metadata  # assuming metadata is stored in "seqExperimentList"
  
  # ensure the condition column exists
  if (!conditionColumn %in% colnames(metadata)) {
    stop(paste("Condition column", conditionColumn, "not found in metadata."))
  }
  
  # create a metadata table with sample names and conditions
  sample_info <- metadata[, c("Name", conditionColumn)]
  colnames(sample_info) <- c("sample", "condition")
  rownames(sample_info) <- sample_info$sample
  
  # ensure testConditions and referenceConditions are valid
  if (any(!(testCondition %in% sample_info$condition)) | any(!(referenceCondition %in% sample_info$condition))) {
    stop("One or more test or reference conditions not found in metadata conditions.")
  }
  if (ror_flag) {
    if (any(!(testControl %in% sample_info$condition)) | any(!(referenceControl %in% sample_info$condition))) {
      stop("One or more control conditions not found in metadata conditions.")
    }
  }  
  
  # convert condition to a factor and set reference level
  sample_info$condition <- factor(sample_info$condition)
  
  # if covariate is provided, include it in the metadata
  if (!is.null(covariateColumn)) {
    if (!covariateColumn %in% colnames(metadata)) {
      stop(paste("Covariate column", covariateColumn, "not found in metadata."))
    }
    sample_info$covariate <- factor(metadata[[covariateColumn]])
  }
  
  # extract raw count data for all samples
  if (useBimapping) {
    count_list <- lapply(seqExperimentList, function(exp) c(exp@region_counts,exp@bimapping_counts))
  }
  else {
    count_list <- lapply(seqExperimentList, function(exp) exp@region_counts)
  }
  # ensure all regions are included (fill missing values with 0)
  all_regions <- unique(unlist(lapply(count_list, names)))
  count_matrix <- do.call(cbind, lapply(count_list, function(vec) {
    aligned <- setNames(rep(0, length(all_regions)), all_regions)
    aligned[names(vec)] <- vec
    return(aligned)
  }))
  rownames(count_matrix) <- all_regions
  colnames(count_matrix) <- sample_names
  count_matrix <- count_matrix[rowSums(count_matrix) > 0,]
  # define the design matrix (with condition as the factor)
  if (!is.null(covariateColumn)) {
    design <- model.matrix(~ 0 + condition + covariate, data = sample_info)
  } else {
    design <- model.matrix(~ 0 + condition, data = sample_info)
  }
  colnames(design) <- gsub("condition", "", colnames(design))
  
  voom_data <- voom(count_matrix, design, plot = FALSE)  # log-transform and normalize
  normcount_matrix <- voom_data$E #expression in log2(CPM)
  rownames(normcount_matrix) <- rownames(count_matrix)
  colnames(normcount_matrix) <- colnames(count_matrix)
  
  # check if all coefficients are estimable (rank of design matrix)
  if (qr(design)$rank < ncol(design)) {
    print("Not all coefficients are estimable due to insufficient data or multicollinearity.\n Performing separate analysis for each comparison.")  
    
    
    # loop over each pair of test and reference conditions
    for (i in 1:length(testCondition)) {
      # create a list of fit results for each pair of testCondition and referenceCondition
      results_list <- list()  
      
      contrast_string <- paste(testCondition[i], "vs", referenceCondition[i])
      # subset count matrix and sample_info for current test and reference condition
      if (ror_flag) {
        subset_samples <- sample_info[sample_info$condition %in% c(testCondition[i], referenceCondition[i],testControl[i], referenceControl[i]), ]
      }
      else {
        subset_samples <- sample_info[sample_info$condition %in% c(testCondition[i], referenceCondition[i]), ]
      }
      
      count_matrix_subset <- count_matrix[, subset_samples$sample]
      sample_info_subset <- droplevels(subset_samples)
      
      # recalculate the design matrix for the subset
      design_subset <- model.matrix(~ 0 + condition + covariate, data = sample_info_subset)
      colnames(design_subset) <- gsub("condition", "", colnames(design_subset))
      
      # apply Voom transformation on the subset
      voom_data_subset <- voom(count_matrix_subset, design_subset, plot = FALSE)
      
      # fit the model using the subset data
      fit_subset <- lmFit(voom_data_subset, design_subset)
      
      # apply contrast for the current test and reference condition
      if (ror_flag) {
        contrast_formula <- paste0("(", testCondition, " - ", testControl, ") - (", referenceCondition, " - ", referenceControl, ")")
      }
      else {
        contrast_formula <- paste(testCondition[i], "-", referenceCondition[i])
      }
      
      contrast_matrix <- makeContrasts(contrasts = contrast_formula, levels = design_subset)
      fit2_subset <- contrasts.fit(fit_subset, contrast_matrix)
      fit2_subset <- eBayes(fit2_subset)
      
      # extract and store the results
      results_subset <- topTable(fit2_subset, number = nrow(count_matrix_subset), sort.by = "P")
      results_subset$Region <- rownames(results_subset)
      results_list[[contrast_string]] <- results_subset
    }
    
  }
  else {
    # apply Voom transformation
    
    # fit the linear model using limma
    fit <- lmFit(voom_data, design)
    
    # create a list of contrast matrices for multiple conditions
    contrasts_list <- list()
    for (i in 1:length(testCondition)) {
      contrast_string <- paste(testCondition[i], "vs", referenceCondition[i])
      
      if (ror_flag) {
        contrast_formula <- paste0("(", testCondition[i], " - ", testControl[i], ") - (", referenceCondition[i], " - ", referenceControl[i], ")")
      }
      else {
        contrast_formula <- paste(testCondition[i], "-", referenceCondition[i])
      }
      contrasts_list[[contrast_string]] <- makeContrasts(contrasts = contrast_formula, levels = design)
    }
    
    # apply contrasts and compute statistics for each contrast
    fit_list <- list()
    for (contrast in names(contrasts_list)) {
      fit2 <- contrasts.fit(fit, contrasts_list[[contrast]])
      fit2 <- eBayes(fit2)
      fit_list[[contrast]] <- fit2
    }
    
    # extract and combine results for all contrasts
    results_list <- list()
    for (contrast in names(fit_list)) {
      results_table <- topTable(fit_list[[contrast]], number = nrow(count_matrix), sort.by = "P")
      results_table$Region <- rownames(results_table)
      results_list[[contrast]] <- results_table
    }
    
  }
  
  return(list(
    normcount_matrix = normcount_matrix[rowSums(normcount_matrix) > 0,],
    comparisons = results_list  ))
})

#computeRepeatMappingStats() characterizes the association of read IDs with annotated repeat types, using maximum overlap width as the assignment criterion. It calculates unique, shared and fractional read counts, as well as a repeat-by-repeat shared-read matrix
computeRepeatMappingStats <- function(grReads, grRepeats) {
  # step 1: find overlaps between reads and repeats
  overlaps <- findOverlaps(grReads, grRepeats)
  
  if (length(overlaps) == 0) {
    message("No overlaps found. Returning default results.")
    return(list(
      counts_vector = setNames(c(length(grReads)), c("No Repeat")),
      fractional_counts = setNames(c(length(grReads)), c("No Repeat")),
      barplot = NULL,
      clustering = NULL
    ))
  }
  
  # extract query (reads) and subject (repeats) hits
  query_hits <- queryHits(overlaps)
  subject_hits <- subjectHits(overlaps)
  overlap_widths <- width(pintersect(grReads[query_hits], grRepeats[subject_hits]))
  
  # create a data.table for overlap information
  overlap_dt <- data.table(
    read_id = names(grReads)[query_hits],
    repeat_type = mcols(grRepeats)$rname[subject_hits],
    overlap_width = overlap_widths
  )
  
  # step 2: assign reads to repeat types with maximum overlap width
  max_overlap_dt <- overlap_dt[overlap_dt[, .I[overlap_width == max(overlap_width)], by = read_id]$V1]
  max_overlap_dt <- max_overlap_dt[, .SD[1], by = .(repeat_type, read_id)]
  # count the number of repeat types each read is assigned to
  max_overlap_dt[, repeat_count := .N, by = read_id]
  
  # step 3: generate counts vector
  
  # add "No Repeat" for reads with no overlaps
  all_read_ids <- unique(names(grReads))
  assigned_read_ids <- unique(max_overlap_dt$read_id)
  norepeat_count <- length(setdiff(all_read_ids, assigned_read_ids))
  
  # step 4: generate fractional vector
  fractional_counts <- max_overlap_dt[, .(fraction = sum(1 / repeat_count)), by = repeat_type][, setNames(fraction, repeat_type)]
  fractional_counts["No Repeat"] <- norepeat_count
  
  # step 5: prepare data for barplot (exclude "No Repeat")
  max_overlap_dt[, is_shared := repeat_count > 1]
  repeat_counts <- max_overlap_dt[, .(
    Unique = sum(!is_shared),
    Shared = sum(is_shared)
  ), by = repeat_type]
  setnames(repeat_counts, c("seqnames", "Unique", "Shared"))
  repeat_counts <- rbind(repeat_counts, data.table("seqnames" = "No Repeat", Unique = norepeat_count, Shared = 0))
  repeat_counts <- as.data.frame(repeat_counts)
  
  # step 6: compute shared reads matrix for clustering (exclude "No Repeat")
  incidence_matrix <- dcast(max_overlap_dt, read_id ~ repeat_type, fun.aggregate = length, value.var = "repeat_type")
  repeat_matrix <- as.matrix(incidence_matrix[, -1, with = FALSE]) # Remove read_id column
  colnames(repeat_matrix) <- names(incidence_matrix)[-1]
  
  # compute shared reads between repeats (repeat-by-repeat matrix)
  shared_reads_matrix <- t(repeat_matrix) %*% repeat_matrix
  
  # step 8: return results
  return(list(
    repeat_counts = repeat_counts,
    fractional_counts = fractional_counts,
    shared_reads_matrix = shared_reads_matrix
  ))
}

#computeBimappingRepeatMappingStats() characterizes the repeat composition of read IDs assigned to a specific pair of genomic region categories
computeBimappingRepeatMappingStats <- function(bimappingName, grReadsList, grRepeatsList) {
  gr_reads <- grReadsList[[bimappingName]]
  regions <- strsplit(bimappingName, " & ")[[1]]
  
  rest_index <- match("rest", regions)
  if (is.na(rest_index)) {
    gr_repeats1 <- grRepeatsList[[regions[1]]]
    gr_repeats2 <- grRepeatsList[[regions[2]]]
    
    # merge seqinfo
    merged_seqinfo <- union(seqlevels(gr_repeats1), seqlevels(gr_repeats2))
    
    # assign the merged seqinfo to both GRanges objects
    seqlevels(gr_repeats1) <- merged_seqinfo
    seqlevels(gr_repeats2) <- merged_seqinfo
    
    gr_repeats <- c(gr_repeats1, gr_repeats2)
  } else {
    gr_repeats <- grRepeatsList[[regions[ifelse(rest_index == 1, 2, 1)]]]
  }
  nreads <- length(unique(names(gr_reads)))
  # Check if gr_repeats is empty
  if (length(gr_repeats) == 0) {
    #message("No repeats found. Returning default results.")
    return(list(
      repeat_counts = data.frame("seqnames" = "No Repeat", Unique = nreads, Shared = 0),
      fractional_counts = setNames(nreads, c("No Repeat")),
      shared_reads_matrix = matrix(0, nrow = 0, ncol = 0)
    ))
  }
  
  # step 1: find overlaps between reads and repeats
  overlaps <- findOverlaps(gr_reads, gr_repeats)
  
  if (length(overlaps) == 0) {
    #message("No overlaps found. Returning default results.")
    return(list(
      repeat_counts = data.frame("seqnames" = "No Repeat", Unique = nreads, Shared = 0),
      fractional_counts = setNames(nreads, c("No Repeat")),
      shared_reads_matrix = matrix(0, nrow = 0, ncol = 0)
    ))
  }
  
  # extract query (reads) and subject (repeats) hits
  query_hits <- queryHits(overlaps)
  subject_hits <- subjectHits(overlaps)
  overlap_widths <- width(pintersect(gr_reads[query_hits], gr_repeats[subject_hits]))
  
  # create a data.table for overlap information
  overlap_dt <- data.table(
    read_id = names(gr_reads)[query_hits],
    repeat_type = mcols(gr_repeats)$rname[subject_hits],
    overlap_width = overlap_widths
  )
  
  # step 2: assign reads to repeat types with maximum overlap width
  max_overlap_dt <- overlap_dt[overlap_dt[, .I[overlap_width == max(overlap_width)], by = read_id]$V1]
  max_overlap_dt <- max_overlap_dt[, .SD[1], by = .(repeat_type, read_id)]
  # Count the number of repeat types each read is assigned to
  max_overlap_dt[, repeat_count := .N, by = read_id]
  
  # add "No Repeat" for reads with no overlaps
  all_read_ids <- unique(names(gr_reads))
  assigned_read_ids <- unique(max_overlap_dt$read_id)
  norepeat_count <- length(setdiff(all_read_ids, assigned_read_ids))
  
  # Step 3: Generate fractional vector
  fractional_counts <- max_overlap_dt[, .(fraction = sum(1 / repeat_count)), by = repeat_type][, setNames(fraction, repeat_type)]
  fractional_counts["No Repeat"] <- norepeat_count
  
  # Step 4: Prepare data for barplot (exclude "No Repeat")
  max_overlap_dt[, is_shared := repeat_count > 1]
  repeat_counts <- max_overlap_dt[, .(
    Unique = sum(!is_shared),
    Shared = sum(is_shared)
  ), by = repeat_type]
  setnames(repeat_counts, c("seqnames", "Unique", "Shared"))
  repeat_counts <- rbind(repeat_counts, data.table("seqnames" = "No Repeat", Unique = norepeat_count, Shared = 0))
  repeat_counts <- as.data.frame(repeat_counts)
  
  # Step 5: Compute shared reads matrix for clustering (exclude "No Repeat")
  incidence_matrix <- dcast(max_overlap_dt, read_id ~ repeat_type, fun.aggregate = length, value.var = "repeat_type")
  repeat_matrix <- as.matrix(incidence_matrix[, -1, with = FALSE]) # remove read_id column
  colnames(repeat_matrix) <- names(incidence_matrix)[-1]
  
  # compute shared reads between repeats (repeat-by-repeat matrix)
  shared_reads_matrix <- t(repeat_matrix) %*% repeat_matrix
  
  # step 6: return results
  return(list(
    repeat_counts = repeat_counts,
    fractional_counts = fractional_counts,
    shared_reads_matrix = shared_reads_matrix
  ))
}

#defines an S4 generic "computeRepeatMappings" function
setGeneric("computeRepeatMappings", function(seqExperiment, grRepeatsList) {
  standardGeneric("computeRepeatMappings")
})

#defines the implementation of "computeRepeatMappings()" for objects of class "seqExperiment": computes repeat-level mapping statistics for both monomapping and bimapping read populations and stores the results in the repeat_mappings slot
setMethod("computeRepeatMappings", "seqExperiment",
          function(seqExperiment, grRepeatsList) {
            # check if computeRepeatMappingStats exists
            if (!exists("computeRepeatMappingStats")) {
              stop("computeRepeatMappingStats function is not defined.")
            }
            # check if computeBimappingRepeatMappingStats exists
            if (!exists("computeBimappingRepeatMappingStats")) {
              stop("computeBimappingRepeatMappingStats function is not defined.")
            }            
            
            # initialize the list for chromosome mappings
            repeat_mappings <- list("region" = list(), "bimapping" = list())
            
            # apply computeRepeatMappingStats on each element of the region_reads list
            for (region in names(seqExperiment@region_reads)) {
              reads <- seqExperiment@region_reads[[region]]
              
              # print real-time progress
              cat("Processing region", region, "\n")
              
              # compute and store chromosome mapping stats
              if (!length(reads) == 0) {
                repeat_mappings[["region"]][[region]] <- computeRepeatMappingStats(reads, grRepeatsList[[region]])
              }
            }
            # apply computeBimappingRepeatMappingStats on each element of the bimapping_reads list            
            for (region in names(seqExperiment@bimapping_reads)) {
              reads <- seqExperiment@bimapping_reads[[region]]
              
              # print real-time progress
              cat("Processing bimapping", region, "\n")
              
              # compute and store chromosome mapping stats
              if (!length(reads) == 0) {
                
                repeat_mappings[["bimapping"]][[region]] <- computeBimappingRepeatMappingStats(region, 
                                                                                               seqExperiment@bimapping_reads,
                                                                                               grRepeatsList)
              }
            }   
            # update the repeat_mappings slot
            seqExperiment@repeat_mappings <- repeat_mappings
            
            # return the updated object
            return(seqExperiment)
          })

# defines an S4 generic "computeAllRepeatMappings" function
setGeneric("computeAllRepeatMappings", function(seqExperimentList, grRepeatsList) {
  standardGeneric("computeAllRepeatMappings")
})

# defines the implementation of "computeAllRepeatMappings()" for objects of class "seqExperimentList": computes repeat-level mapping statistics for all sequencing experiments in the collection
setMethod("computeAllRepeatMappings", "seqExperimentList", function(seqExperimentList, grRepeatsList) {
  # check that each element in the list is a "seqExperiment" object
  if (any(!sapply(seqExperimentList@experiments, inherits, "seqExperiment"))) {
    stop("All elements in the list must be seqExperiment objects.")
  }
  
  # iterate over each "seqExperiment" object in the list
  for (name in names(seqExperimentList)) {
    print(paste("Computing repeat mappings for seqExperiment", name))
    
    # update the chromosome mappings using the updateChromosomeMappings method
    seqExperimentList[[name]] <- computeRepeatMappings(seqExperimentList[[name]], grRepeatsList)
  }
  
  # return the updated list of "seqExperiment" objects
  return(seqExperimentList)
})

#defines an S4 generic "plotRepeatSummary" function
setGeneric("plotRepeatSummary", function(seqExperiment, regionTypes) {
  standardGeneric("plotRepeatSummary")
})

#"plotRepeatSummary()" generates stacked barplots showing unique and shared read IDs per repeat type, for selected monomapping regions or bimapping region pairs
setMethod("plotRepeatSummary", "seqExperiment", function(seqExperiment, regionTypes) {
  # ensure regions is a character vector
  if (!is.character(regionTypes)) {
    stop("Regions should be a character vector.")
  }
  
  for (region in regionTypes) {
    # check if the region exists in repeat_mappings
    if ((region %in% names(seqExperiment@repeat_mappings$region))) {
      repeat_summary <- seqExperiment@repeat_mappings$region[[region]]$repeat_counts
    } else if ((region %in% names(seqExperiment@repeat_mappings$bimapping))) {
      repeat_summary <- seqExperiment@repeat_mappings$bimapping[[region]]$repeat_counts
    } else {
      warning(paste("Region", region, "not found in repeat_mappings. Skipping."))
      next
    }
    
    if (is.null(repeat_summary)) {
      warning(paste("repeat_counts is missing from region", region, "in the seqExperiment object. Skipping."))
      next
    }
    
    # reshape the data for ggplot
    repeat_summary_long <- reshape2::melt(repeat_summary, id = "seqnames", variable.name = "read_type")
    
    # reorder factor levels so "No Repeat" is always last
    repeat_summary_long$seqnames <- factor(
      repeat_summary_long$seqnames,
      levels = c(sort(unique(repeat_summary_long$seqnames[repeat_summary_long$seqnames != "No Repeat"])), "No Repeat")
    )
    
    # compute scaling factor for secondary axis
    max_repeat <- max(repeat_summary_long$value[repeat_summary_long$seqnames != "No Repeat"], na.rm = TRUE)
    max_norepeat <- max(repeat_summary_long$value[repeat_summary_long$seqnames == "No Repeat"], na.rm = TRUE)
    
    # compute scaling factor, but only if No Repeat is at least 2 times the max_repeat
    scale_factor <- ifelse(max_norepeat >= 2 * max_repeat, max_repeat / max_norepeat, 1)
    
    # add scaled value directly in the dataframe
    repeat_summary_long$rescaled_value <- ifelse(
      repeat_summary_long$seqnames == "No Repeat", 
      repeat_summary_long$value * scale_factor, 
      repeat_summary_long$value
    )
    
    # convert read_type to character before modification
    repeat_summary_long$read_type <- as.character(repeat_summary_long$read_type)
    
    # assign "No Repeat" category for the appropriate entries
    repeat_summary_long$read_type[repeat_summary_long$seqnames == "No Repeat"] <- "No Repeat"
    
    # convert back to factor to preserve ggplot order
    repeat_summary_long$read_type <- factor(repeat_summary_long$read_type, levels = c("Unique", "Shared", "No Repeat"))
    
    # create the bar plot using ggplot
    barplot <- ggplot(repeat_summary_long, aes(x = seqnames, fill = read_type, y = rescaled_value)) +
      geom_bar(position = "stack", stat = "identity") +
      labs(
        title = paste("Unique and Shared Read IDs per Repeat in", region, "region"),
        x = "Repeat Type",
        y = "Number of Read IDs",
        fill = "Read Type"
      ) +
      # apply non-scientific notation to y axis labels
      scale_y_continuous(labels = scales::comma,
                         sec.axis = sec_axis(~ . / scale_factor, name = "No Repeat Count", labels = scales::comma)) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      scale_fill_manual(values = c("Unique" = "steelblue", "Shared" = "orange", "No Repeat" = "red"))
    
    # print the plot
    print(barplot)
  }
})

#defines an S4 generic "plotRepeatHC" function
setGeneric("plotRepeatHC", function(seqExperiment, regionTypes, method = "raw") {
  standardGeneric("plotRepeatHC")
})

# "plotRepeatHC()" generates hierarchically clustered heatmaps of shared read IDs between repeat types, for selected monomapping regions or bimapping region pairs. It is the repeat-level counterpart of "plotChromosomeHC()"
setMethod("plotRepeatHC", "seqExperiment", function(seqExperiment, regionTypes, method = "raw") {
  
  # ensure regions is a character vector
  if (!is.character(regionTypes)) {
    stop("Regions should be a character vector.")
  }
  
  for (region in regionTypes) {
    # check if the region exists in repeat_mappings
    if ((region %in% names(seqExperiment@repeat_mappings$region))) {
      shared_reads <- seqExperiment@repeat_mappings$region[[region]]$shared_reads_matrix
    } else if ((region %in% names(seqExperiment@repeat_mappings$bimapping))) {
      shared_reads <- seqExperiment@repeat_mappings$bimapping[[region]]$shared_reads_matrix
    } else {
      warning(paste("Region", region, "not found in repeat_mappings. Skipping."))
      next
    }
    
    keep_shared <- rowSums(shared_reads > 0) >= 2
    if (!any(keep_shared)) {
      cat("No overlap found.")
      return(invisible(NULL)) 
    }
    shared_reads <- shared_reads[keep_shared, keep_shared]
    
    if (any(shared_reads != 0)) {
      if (method == "jaccard") {
        set_sizes <- diag(shared_reads)
        jaccard_matrix <- matrix(0, nrow = nrow(shared_reads), ncol = ncol(shared_reads), 
                                 dimnames = list(rownames(shared_reads), colnames(shared_reads)))
        for (i in seq_len(nrow(shared_reads))) {
          for (j in seq_len(ncol(shared_reads))) {
            union_size <- set_sizes[i] + set_sizes[j] - shared_reads[i, j]
            if (union_size > 0) {
              jaccard_matrix[i, j] <- shared_reads[i, j] / union_size
            }
          }
        }
        shared_reads <- jaccard_matrix
        dist_matrix <- as.dist(1 - jaccard_matrix / max(jaccard_matrix, na.rm = TRUE))
      } else {
        diag(shared_reads) <- 0
        dist_matrix <- as.dist(1 - shared_reads / max(shared_reads, na.rm = TRUE))
      }
      
      hc <- hclust(dist_matrix)
      dend <- as.dendrogram(hc)
      
      # set diagonal values to grey and order matrix
      diag(shared_reads) <- NA
      # define color mapping (white to red, grey for diagonal)
      col_fun <- colorRamp2(c(0, 
                              max(shared_reads, na.rm = TRUE)), 
                            c("white", "red"))
      
      # plot heatmap with hierarchical clustering
      heatmap_plot <- Heatmap(
        shared_reads, 
        height = unit(nrow(shared_reads) * 1, "cm"), 
        name = ifelse(method == "jaccard", "Jaccard\nCoefficient", "Shared\nReads"), 
        col = col_fun, 
        cluster_rows = dend, 
        cluster_columns = dend, 
        show_row_dend = TRUE, 
        show_column_dend = TRUE, 
        column_title = paste("Shared Reads Heatmap for", region),
        row_names_side = "left",
        column_names_side = "top",
        na_col = "grey",  # Grey color for diagonal
        
      )
      draw(heatmap_plot, padding = unit(c(2, 2, 2, 10), "mm"))
    }
  }
})

#defines an S4 generic "compareRepSamplePairs" function
setGeneric(
  "compareRepSamplePairs",
  function(seqExperimentList, testList, refList, regionType) {
    standardGeneric("compareRepSamplePairs")
  }
)

#"compareRepSamplePairs()" performs repeat-level differential enrichment analysis between individual sequencing samples, within a selected monomapping region or bimapping region pair
setMethod(
  "compareRepSamplePairs",
  "seqExperimentList",
  function(seqExperimentList, testList, refList, regionType) {
    # check if lengths are unequal and create all-vs-all comparison pairs if necessary
    comparison_pairs <- if (length(testList) != length(refList)) {
      expand.grid(test = testList, ref = refList, stringsAsFactors = FALSE)
    } else {
      data.frame(test = testList, ref = refList)
    }
    
    # step 1: collect all unique sample names
    all_samples <- unique(c(testList, refList))
    
    # step 2: construct count matrix
    all_counts <- list()
    total_counts <- c()
    for (sample in all_samples) {
      if ((regionType %in% names(seqExperimentList[[sample]]@repeat_mappings$region))) {
        region_counts <- seqExperimentList[[sample]]@repeat_mappings$region[[regionType]]$fractional_counts
        total_counts <- c(total_counts, sum(seqExperimentList[[sample]]@region_counts))
        
      } else if ((regionType %in% names(seqExperimentList[[sample]]@repeat_mappings$bimapping))) {
        region_counts <- seqExperimentList[[sample]]@repeat_mappings$bimapping[[regionType]]$fractional_counts
        total_counts <- c(total_counts, sum(seqExperimentList[[sample]]@region_counts)+sum(seqExperimentList[[sample]]@bimapping_counts))
      } else {
        warning(paste("Region", regionType, "not found in repeat_mappings. Skipping."))
        next
      }
      all_counts[[sample]] <- region_counts
      
      
    }
    names(total_counts) <- all_samples
    
    # get all regions across samples
    all_regions <- unique(unlist(lapply(all_counts, names)))
    
    # align counts for all samples
    count_matrix <- sapply(all_counts, function(counts) {
      aligned_counts <- setNames(rep(0, length(all_regions)), all_regions)
      aligned_counts[names(counts)] <- counts
      return(aligned_counts)
    })
    rownames(count_matrix) <- all_regions
    total_counts <- total_counts[colnames(count_matrix)]
    
    # step 3: compute CPM Matrix
    CPM_matrix <- sweep(count_matrix, 2, total_counts, FUN = "/") * 1e6
    
    # step 4: perform All Comparisons
    comparison_results <- list()
    
    for (i in seq_along(testList)) {
      test_sample <- testList[i]
      ref_sample <- refList[i]
      comparison_string <- paste0(test_sample, "_vs_", ref_sample)
      
      comparison_df <- chisquareCompare(test_sample, ref_sample, CPM_matrix, count_matrix, total_counts, simulate.p.value = TRUE)
      
      # store results
      comparison_results[[comparison_string]] <- comparison_df
      
    }
    
    return(list(
      region_type = regionType,
      CPM_matrix = CPM_matrix[rowSums(CPM_matrix) > 0, ],
      comparisons = comparison_results  
      
    ))
    
  })

####### ---- PREPARING THE LINEAR ANNOTATION ---- #######

renamed.regions <- c( "asatactive","asatinactive","asatdivergent","asatmon",
                      "bsat","gsat","hsat1B","hsat1A","hsat2","hsat3","othercensat",
                      "ct","telo","subtelo","rDNA",
                      "TES","genebody","TSS","intergenic")

names(renamed.regions) <- c( "active","inactive","divergent","mon",
                             "bsat","gsat","hsat1B","hsat1A","hsat2","hsat3","censat",
                             "ct","telo","subtelo","rDNA",
                             "TES","genebody","TSS","intergenic")  

#path to linear_reference_T2TCHM13(v2.0).bed
censat.table <- read.table("data/input/linear_annotation_T2TCHM13v2.0.bed", sep="\t",header=FALSE)

censat.table[,2] <- censat.table[,2]+1 

censat.table[,4] <- NULL 

colnames(censat.table) <- c("chr","start","end","rname") 

censat.table$rname <- renamed.regions[censat.table$rname]

censat.gr <- makeGRangesFromDataFrame(censat.table,keep.extra.columns=TRUE) 

censat.df <- as.data.frame(censat.gr)

####### ---- PREPARING THE RMSK ANNOTATION INTERSECTED WITH THE LINEAR REPEATOME ---- #######

unique.rname <- names(renamed.regions) 
unique.rname <- unique.rname[!unique.rname %in% c("TSS", "TES", "genebody", "intergenic")] 

rmas.blacklist <- c("Simple_repeat","Unknown","Satellite/subtelo","Low_complexity","Satellite/centr",
                    "Satellite/acro","Satellite") 

rmask.dir <- "data/input/linear_rm_intersection" 
rmask.paths <- file.path(rmask.dir, paste(unique.rname,"rm.bed", sep="_")) 

region.rmask <-lapply(rmask.paths, read.table, sep="\t",comment.char="",header=FALSE) 
region.rmask <- lapply(region.rmask, function(mat) {mat[,2] <- mat[,2]+1; return(mat)})
region.rmask <- lapply(region.rmask, function(mat) {mat[,4] <- sapply(strsplit(mat[,4], "#"), `[`, 2); return(mat)}) 
region.rmask <- lapply(region.rmask, function(mat) mat[!(mat[,4]%in%rmas.blacklist),]) 
region.rmask <- lapply(region.rmask, function(mat) {colnames(mat) <- c("chr","start","end","rname"); return(mat)}) 
region.rmask <- lapply(region.rmask, makeGRangesFromDataFrame, keep.extra.columns=TRUE) 
names(region.rmask) <- unique.rname #First assigns raw region names
names(region.rmask) <- renamed.regions[names(region.rmask)] 

####### ---- CREATING SAMPLE METADATA TABLE ---- #######

sample.table <- data.frame("Name"=c("Input","CENPA"),
                           "Path"=c("data/input/SRR13278682_Input.bed",
                                    "data/input/SRR13278684_CENPA.bed"),
                           "Format"=c("BED","BED"),
                           "removeDuplicates"=c(TRUE,TRUE))

# define the sample metadata table for an experiment with three biological replicates per condition
#sample.table <- data.frame("Name" = c("Control_1", "Control_2", "Control_3", "Treatment_1", "Treatment_2", "Treatment_3"),
                           #"Path" = c("/path/to/Control_rep1.bed",
                                      #"/path/to/Control_rep2.bed",
                                      #"/path/to/Control_rep3.bed",
                                      #"/path/to/Treatment_rep1.bed",
                                      #"/path/to/Treatment_rep2.bed",
                                      #"/path/to/Treatment_rep3.bed"),
                           #"Format" = rep("BED", 6),
                           #"removeDuplicates" = rep(TRUE, 6),
                           #"Group" = c("Control", "Control", "Control",
                                       #"Treatment", "Treatment", "Treatment"))

# define the sample metadata table for ratio-of-ratios differential enrichment analysis, including four experimental groups with three biological replicates each
#sample.table <- data.frame(
  #"Name" = c("Treatment_1", "Treatment_2", "Treatment_3", "Treatment_Control_1", "Treatment_Control_2", "Treatment_Control_3", "Control_1", "Control_2", "Control_3", "Control_Control_1", "Control_Control_2", "Control_Control_3"),
  #"Path" = c("/path/to/Treatment_rep1.bed",
             #"/path/to/Treatment_rep2.bed",
             #"/path/to/Treatment_rep3.bed",
             #"/path/to/Treatment_Control_rep1.bed",
             #"/path/to/Treatment_Control_rep2.bed",
             #"/path/to/Treatment_Control_rep3.bed",
             #"/path/to/Control_rep1.bed",
             #"/path/to/Control_rep2.bed",
             #"/path/to/Control_rep3.bed",
             #"/path/to/Control_Control_rep1.bed",
             #"/path/to/Control_Control_rep2.bed",
             #"/path/to/Control_Control_rep3.bed"),
  #"Format" = rep("BED", 12),
  #"removeDuplicates" = rep(TRUE, 12),
  #"Group" = rep(c("Treatment", "Treatment_Control",
                  #"Control", "Control_Control"), each = 3))

# define the sample metadata table for replicate-aware differential enrichment analysis, including experimental groups and cell type as a covariate
#sample.table <- data.frame(
  #"Name" = c("Control_1", "Control_2", "Control_3", "Treatment_1", "Treatment_2", "Treatment_3"),
  #"Path" = c("/path/to/Control_rep1.bed",
             #"/path/to/Control_rep2.bed",
             #"/path/to/Control_rep3.bed",
             #"/path/to/Treatment_rep1.bed",
             #"/path/to/Treatment_rep2.bed",
             #"/path/to/Treatment_rep3.bed"),
  #"Format" = rep("BED", 6),
  #"removeDuplicates" = rep(TRUE, 6),
  #"Group" = c("Control", "Control", "Control",
              #"Treatment", "Treatment", "Treatment"),
  #"CellType" = c("CellType1", "CellType1", "CellType2",
                 #"CellType1", "CellType1", "CellType2"))

####### ---- CREATING EXPERIMENT LIST ---- ########

experiment.list <- create_seqExperimentListFromTable(sample.table, censat.gr)

####### ---- UPDATE EXPERIMENT LIST WITH CHROMOSOME-SPECIFIC DATA ---- #######

experiment.list <- computeAllChromosomeMappings(experiment.list) 

####### ---- UPDATE EXPERIMENT LIST WITH RMSK INTERSECTION DATA ---- #######

experiment.list <- computeAllRepeatMappings(experiment.list, region.rmask)

####### ---- SAVE OR LOAD RDS FILE ---- #######
saveRDS(experiment.list, file = "data/results/CENPA_INPUT.rds")

#experiment.list <- readRDS("data/reults/CENPA_INPUT.rds")

####### ---- REPEATS ENRICHMENT ANALYSIS OF SEQUENCING DATASETS ---- #######

# retrieve the annotation-level mapping statistics (notice that ~99% of reads are mono-annotated)
experiment.list[["Input"]]@mapping_stats
experiment.list[["CENPA"]]@mapping_stats

# visualize absolute and relative bi-annotation read counts across annotation pairs 
#plotBimapping(experiment.list[["Input"]])
#plotBimapping(experiment.list[["CENPA"]])

# retrieve the number of mono-annotation read IDs per annotation category 
#experiment.list[["Input"]]@region_counts
#experiment.list[["CENPA"]]@region_counts

# retrieve the number of bi-annotation read IDs for each annotation category pair 
#experiment.list[["Input"]]@bimapping_counts
#experiment.list[["CENPA"]]@bimapping_counts

# perform and plot pairwise differential enrichment analysis of CENPA versus Input using only read IDs assigned to a single annotation (mono-annotated reads constitute the vast majority of all processed read IDs in both samples)
compare.results <- compareSamplePairs(experiment.list,
                                      c("CENPA"),
                                      c("Input"),
                                      useBimapping = FALSE)
plotSamplePairsHeatmap(
  compare.results,
  #user-adjustable parameters (reported default values)
  PCut = 0.05, # p-value significance threshold 
  log2fcCut = 0.58, #	absolute log2FC threshold 
  useAdjP = TRUE, # use BH-adjusted p-values; FALSE uses raw p-values
  valueLimit = 3, #	colour scale limits, from −3 (blue) to +3 (red)
  contrastSplit = NULL, #	group comparison rows into separate blocks
  plotCPM = FALSE # plot scaled log2(CPM+1) instead of log2FC when TRUE
)

# perform and plot pairwise differential enrichment analysis of CENPA versus Input using both mono-annotated and bi-annotated read counts
compare.results.bimapping <- compareSamplePairs(experiment.list,
                                                c("CENPA"),
                                                c("Input"),
                                                useBimapping = TRUE)
plotSamplePairsHeatmap(
  compare.results.bimapping,
  #user-adjustable parameters (reported default values)
  PCut = 0.05, # p-value significance threshold 
  log2fcCut = 0.58, #	absolute log2FC threshold 
  useAdjP = TRUE, # use BH-adjusted p-values; FALSE uses raw p-values
  valueLimit = 3, #	colour scale limits, from −3 (blue) to +3 (red)
  contrastSplit = NULL, #	group comparison rows into separate blocks
  plotCPM = FALSE # plot scaled log2(CPM+1) instead of log2FC when TRUE
)

####### ---- REPEATS ENRICHMENT ANALYSIS OF SEQUENCING DATASETS AT CHROMOSOME RESOLUTION ---- #######

# visualize chromosome-specific and shared read IDs across chromosomes for the selected annotation categories 
#plotChromosomeSummary(experiment.list[["Input"]], c("asatactive","asatinactive","asatdivergent","asatmon","bsat","gsat","hsat1A","hsat1B","hsat2","hsat3","othercensat","ct","telo","subtelo","rDNA"))
#plotChromosomeSummary(experiment.list[["CENPA"]], c("asatactive","asatinactive","asatdivergent","asatmon","bsat","gsat","hsat1A","hsat1B","hsat2","hsat3","othercensat","ct","telo","subtelo","rDNA"))

# retrieve the percentage of read IDs mapping to multiple chromosomes within each annotation category 
#sapply(experiment.list[["Input"]]@chromosome_mappings, function(x) x$multi_chromosome_percentage)
#sapply(experiment.list[["CENPA"]]@chromosome_mappings, function(x) x$multi_chromosome_percentage)

# retrieve the distribution of read IDs by number of mapped chromosomes within each annotation category 
#lapply(experiment.list[["Input"]]@chromosome_mappings, function(x) x$mapping_stats)
#lapply(experiment.list[["CENPA"]]@chromosome_mappings, function(x) x$mapping_stats)

# visualize and hierarchically cluster chromosomes based on shared read IDs within a user-selected annotation and sample
plotChromosomeHC(experiment.list$Input,"asatactive") 

# visualize and hierarchically cluster chromosomes based on Jaccard similarity of shared read IDs within a user-selected annotation and sample
#plotChromosomeHC(experiment.list$Input,"asatactive", method="jaccard") 

# perform and plot chromosome-level differential enrichment analysis of CENPA versus Input within a user-selected annotation category, using only chromosome-specific mono-annotated read counts
compare.chrom.results <- compareChromSamplePairs(experiment.list,
                                                 c("CENPA"),
                                                 c("Input"),
                                                 "gsat",
                                                 useBimapping = FALSE)
plotChromRepSamplePairsHeatmap(
  compare.chrom.results,
  #user-adjustable parameters (reported default values)
  PCut = 0.05, # p-value significance threshold
  log2fcCut = 0.58, #	absolute log2FC threshold 
  useAdjP = TRUE, # use BH-adjusted p-values; FALSE uses raw p-values
  valueLimit = 3, #	colour scale limits, from −3 (blue) to +3 (red)
  contrastSplit = NULL, #	group comparison rows into separate blocks
  plotCPM = FALSE # plot scaled log2(CPM+1) instead of log2FC when TRUE
)

# perform and plot chromosome-level differential enrichment analysis of CENPA versus Input within a user-selected annotation category, including both chromosome-specific and chromosome-bimapping read counts
#compare.chrom.results.bimapping <- compareChromSamplePairs(experiment.list,
                                                           #c("CENPA"),
                                                           #c("Input"),
                                                           #"gsat", useBimapping = TRUE)
#plotChromRepSamplePairsHeatmap(
  #compare.chrom.results.bimapping,
  #user-adjustable parameters (reported default values)
  #PCut = 0.05, # p-value significance threshold
  #log2fcCut = 0.58, #	absolute log2FC threshold 
  #useAdjP = TRUE, # use BH-adjusted p-values; FALSE uses raw p-values
  #valueLimit = 3, #	colour scale limits, from −3 (blue) to +3 (red)
  #contrastSplit = NULL, #	group comparison rows into separate blocks
  #plotCPM = FALSE # plot scaled log2(CPM+1) instead of log2FC when TRUE
#)

####### ---- REPLICATE-AWARE DIFFERENTIAL ENRICHMENT ANALYSIS  ---- #######

# perform and plot replicate-aware differential enrichment analysis between experimental conditions using limma-voom
#limma.results <- compareSampleGroups(seqExperimentList = experiment.list,
                                     #conditionColumn = "Group",
                                     # specify the test and reference condition names as defined in the metadata of seqExperimentList object
                                     #testCondition = c("Treatment"),
                                     #referenceCondition = c("Control"))
#plotSampleGroupsHeatmap(
  #limma.results,
  #user-adjustable parameters (reported default values)
  #PCut = 0.05, # p-value significance threshold
  #log2fcCut = 0.58, #	absolute log2FC threshold 
  #useAdjP = TRUE, # use BH-adjusted p-values; FALSE uses raw p-values
  #contrastSplit = NULL, #	group comparison rows into separate blocks
  #valueLimit = 3, #	colour scale limits, from −3 (blue) to +3 (red)
  #plotCPM = FALSE # scaled voom-transformed log2CPM values 
#)

# perform and plot replicate-aware differential enrichment analysis between experimental conditions using limma-voom using both mono-annotated and bi-annotated read counts
#limma.results.bimapping <- compareSampleGroups(seqExperimentList = experiment.list,
                                               #conditionColumn = "Group",
                                               #testCondition = c("Treatment"),
                                               #referenceCondition = c("Control"),
                                               #useBimapping = TRUE)
#plotSampleGroupsHeatmap(
  #limma.results.bimapping,
  #user-adjustable parameters (reported default values)
  #PCut = 0.05, # p-value significance threshold
  #log2fcCut = 0.58, # absolute log2FC threshold 
  #useAdjP = TRUE, # use BH-adjusted p-values; FALSE uses raw p-values
  #contrastSplit = NULL, #	group comparison rows into separate blocks
  #valueLimit = 3, #	colour scale limits, from −3 (blue) to +3 (red)
  #plotCPM = FALSE  # scaled voom-transformed log2CPM values
#)

# perform and plot ratio-of-ratios differential enrichment analysis using limma-voom
#limma.results.ror <- compareSampleGroups(
  #seqExperimentList = experiment.list,
  #conditionColumn = "Group",
  #testCondition = c("Treatment"), # test condition
  #referenceCondition = c("Control"), # reference condition
  #testControl = c("Treatment_Control"), # control for the test condition
  #referenceControl = c("Control_Control"), # control for the reference condition
  #useBimapping = FALSE # to include both mono-annotated and bi-annotated reads set to TRUE
#)
#plotSampleGroupsHeatmap(
  #limma.results.ror,
  #user-adjustable parameters (reported default values)
  #PCut = 0.05, # p-value significance threshold
  #log2fcCut = 0.58, # absolute log2FC threshold
  #useAdjP = TRUE, # use BH-adjusted p-values; FALSE uses raw p-values
  #contrastSplit = NULL, #	group comparison rows into separate blocks
  #valueLimit = 3, #	colour scale limits, from −3 (blue) to +3 (red)
  #plotCPM = FALSE # scaled voom-transformed log2CPM values
#)

# perform and plot replicate-aware differential enrichment analysis while adjusting for cell-type effects
 #limma.results <- compareSampleGroups(
  #seqExperimentList = experiment.list,
  #conditionColumn = "Group",
  #testCondition = c("Treatment"),
  #referenceCondition = c("Control"),
  #covariateColumn = "CellType",
  #useBimapping = FALSE
#)
#plotSampleGroupsHeatmap(
  #limma.results,
  #user-adjustable parameters (reported default values)
  #PCut = 0.05, # p-value significance threshold
  #log2fcCut = 0.58,  # absolute log2FC threshold
  #useAdjP = TRUE, # use BH-adjusted p-values; FALSE uses raw p-values
  #contrastSplit = NULL, #	group comparison rows into separate blocks
  #valueLimit = 3, #	colour scale limits, from −3 (blue) to +3 (red)
  #plotCPM = FALSE # scaled voom-transformed log2CPM values
#)

####### ---- RMSK INTERSECTION DIFFERENTIAL ENRICHMENT ANALYSIS  ---- #######

# visualize and hierarchically cluster RMSK repeat types based on shared read IDs within a user-selected annotation category 
#plotRepeatHC(experiment.list$Input, c("asatactive")) 
#plotRepeatHC(experiment.list$CENPA, c("asatactive")) 

# visualize and hierarchically cluster RMSK repeat types based on the Jaccard similarity of their read ID populations within a user-selected annotation category
#plotRepeatHC(experiment.list$Input, c("asatactive"), method="jaccard")
#plotRepeatHC(experiment.list$CENPA, c("asatactive"), method="jaccard")

# visualize the number of read IDs assigned exclusively to individual RMSK repeat types or shared among multiple repeat types within a user-selected annotation category
#plotRepeatSummary(experiment.list$Input, c("asatactive")) 
#plotRepeatSummary(experiment.list$CENPA, c("asatactive")) 

# perform and plot RMSK differential enrichment analysis of CENPA versus Input within a user-selected category of the linear annotation using fractional read counts
compare.repeats <- compareRepSamplePairs(experiment.list,
                                         c("CENPA"),
                                         c("Input"),
                                         "asatactive")
plotChromRepSamplePairsHeatmap(
  compare.repeats,
  #user-adjustable parameters (reported default values)
  PCut = 0.05, # 	p-value significance threshold
  log2fcCut = 0.58, # absolute log2FC significance threshold
  useAdjP = TRUE, # use adjusted or raw p-values
  valueLimit = 3, # 	colour scale limits
  contrastSplit = NULL, # group comparisons into separate blocks.
  plotCPM = FALSE # display log2(CPM+1) instead of log2FC when TRUE
)

# retrieve region pairs containing bi-annotated reads for which RMSK-level mapping statistics have been computed
#names(experiment.list[["Input"]]@repeat_mappings$bimapping)
#names(experiment.list[["CENPA"]]@repeat_mappings$bimapping)

# visualize and hierarchically cluster RMSK repeat types based on shared read IDs within a user-selected bi-annotated annotation pair 
# ensure that the selected annotation pair is present in the repeat_mappings$bimapping component of the sample being analysed
#plotRepeatHC(experiment.list$Input, c("asatactive & asatdivergent"))
#plotRepeatHC(experiment.list$CENPA, c("asatactive & asatdivergent"))

# visualize and hierarchically cluster RMSK repeat types based on the Jaccard similarity of their read ID populations within a user-selected bi-annotated pair 
# ensure that the selected annotation pair is present in the repeat_mappings$bimapping component of the sample being analysed
#plotRepeatHC(experiment.list$Input, c("asatactive & asatdivergent"), method="jaccard") 
#plotRepeatHC(experiment.list$CENPA, c("asatactive & asatdivergent"), method="jaccard") 

# visualize the number of read IDs assigned exclusively to individual RMSK repeat types or shared among multiple RMSK repeat types within a user-selected bi-annotated annotation pair 
# ensure that the selected annotation pair is present in the repeat_mappings$bimapping component of the sample being analysed
#plotRepeatSummary(experiment.list$Input, c("asatactive & asatdivergent"))
#plotRepeatSummary(experiment.list$CENPA, c("asatactive & asatdivergent"))

# perform and plot RMSK-level enrichment of CENPA versus Input in reads co-annotated to two annotations to highlight enrichment associated with ambiguous repeat assignments
# ensure that the selected region pair is present in the repeat_mappings$bimapping component of both test and reference samples 
#compare.repeats <- compareRepSamplePairs(experiment.list,
                                         #c("CENPA"),
                                         #c("Input"),
                                         #"asatactive & asatdivergent") 
#plotChromRepSamplePairsHeatmap(
  #compare.repeats,
  #user-adjustable parameters (reported default values)
  #PCut = 0.05, # 	p-value significance threshold
  #log2fcCut = 0.58, # absolute log2FC significance threshold
  #useAdjP = TRUE, # use adjusted or raw p-values
  #valueLimit = 3, # 	colour scale limits
  #contrastSplit = NULL, # group comparisons into separate blocks.
  #plotCPM = FALSE # display log2(CPM+1) instead of log2FC when TRUE
#)