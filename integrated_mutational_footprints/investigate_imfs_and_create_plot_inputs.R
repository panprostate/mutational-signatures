# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# clean the workspace
rm(list=ls())

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Inputs and Outputs
# -----------------------------------------------------------------------------
opt = list()
opt$ppcg_mutational_feature_chart = paste("ppcg_mutational_fc.tsv", sep="")
opt$results_dir = paste("../results", sep="")

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Create the results directory
# -----------------------------------------------------------------------------
dir.create(opt$results_dir, showWarnings = FALSE)

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Samples for the plot
# -----------------------------------------------------------------------------
PPCG.TABLE.ALL = 
  read.table(opt$ppcg_mutational_feature_chart,
             h = TRUE, 
             sep = "\t",
             as.is = T,
             stringsAsFactors = FALSE)
PPCG.TABLE = PPCG.TABLE.ALL[PPCG.TABLE.ALL$selected_one_sample_per_donor==T & !is.na(PPCG.TABLE.ALL$selected_one_sample_per_donor),]
PPCG.TABLE = PPCG.TABLE[PPCG.TABLE$SampleType=="TUM" & !is.na(PPCG.TABLE$SampleType),]

# Remove samples that have assigned only artifact signatures
sigs.SBS = 
  grep(x=grep(x=colnames(PPCG.TABLE), pattern="SBS", value=T), 
       pattern="_", value=T, invert = T)
sigs.SBS.artefacts = c("SBS52", "SBS54")
sigs.SBS.non_artefacts = sigs.SBS[!(sigs.SBS %in% sigs.SBS.artefacts)]

samples.artefacts_sigs_only = 
  PPCG.TABLE[(rowSums(PPCG.TABLE[,sigs.SBS.non_artefacts]) == 0),]

PPCG.TABLE = PPCG.TABLE[!(PPCG.TABLE$WGS_AssayID %in% samples.artefacts_sigs_only[,"WGS_AssayID"]),] 

# Remove samples with less than 100 SNVs
samples.less_100_SNVs = 
  PPCG.TABLE[(rowSums(PPCG.TABLE[,sigs.SBS.non_artefacts]) < 100),]
PPCG.TABLE = PPCG.TABLE[!(PPCG.TABLE$WGS_AssayID %in% samples.less_100_SNVs[,"WGS_AssayID"]),] 

# Keep only samples with copy number profile
PPCG.TABLE = PPCG.TABLE[!is.na(PPCG.TABLE$nCNAs),] 

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# TMB burden log-space
# -----------------------------------------------------------------------------
df.SDIC.SNVb_IDb = PPCG.TABLE

# Calculate the TMB
df.SDIC.SNVb_IDb[,"TMB"] = 
  df.SDIC.SNVb_IDb[,"SBS_burden"] + df.SDIC.SNVb_IDb[,"ID_burden"]
# -----------------------------------------------------------------------------
# log10
# -----------------------------------------------------------------------------
# log TMB
df.SDIC.SNVb_IDb[,"log10TMB"] = 
  log10(df.SDIC.SNVb_IDb[,"TMB"]+1)
# log SNV
df.SDIC.SNVb_IDb[,"log10SNV"] = 
  log10(df.SDIC.SNVb_IDb[,"SBS_burden"]+1)
# log Indel
df.SDIC.SNVb_IDb[,"log10Indel"] = 
  log10(df.SDIC.SNVb_IDb[,"ID_burden"]+1)

# Columns with pathway deficiency annotations
pathway_columns = c("BER","HRD","MMRD","NEHJ","NER")

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Curate the data
# -----------------------------------------------------------------------------
# Set the row names
rownames(df.SDIC.SNVb_IDb) =
  sapply(strsplit(x=df.SDIC.SNVb_IDb[,"WGS_AssayID"], split="_"),
         function(x) {return(x[1])})

# Indel signature name
colnames(df.SDIC.SNVb_IDb) = gsub("ID83C", "IDC", colnames(df.SDIC.SNVb_IDb))

# SV signature names
colnames(df.SDIC.SNVb_IDb) = gsub("cSV_sig_", "SV", colnames(df.SDIC.SNVb_IDb))

# SBS signature columns
grep_SBS = grep(x=colnames(df.SDIC.SNVb_IDb), pattern="SBS", value=T)
sigs.SBS = grep(x=grep_SBS, pattern="_prop", value=T, invert = F)

# ID signature columns
grep_ID = grep(x=colnames(df.SDIC.SNVb_IDb), pattern="ID", value=T)
sigs.ID = grep(x=grep_ID[!(grep_ID %in% c("PPCG_Donor_ID", "WGS_AssayID", "Donor_UUID", "Local_Donor_ID"))], pattern="_prop", value=T, invert = F)

# SV signature columns
grep_SV = grep(x=colnames(df.SDIC.SNVb_IDb), pattern="SV", value=T)
sigs.SV = grep(x=grep(x=grep(x=grep_SV, pattern="_scaled", value=T, invert = T), 
                      pattern="_prop", value=T, invert = F),
               pattern="no_cSV_sig_prop", value=T, invert = T)

# CN signature columns
grep_CN = grep(x=colnames(df.SDIC.SNVb_IDb), pattern="CX", value=T)
sigs.CN = grep(x=grep_CN, pattern="_scaled", value=T, invert = T)

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Analyse CIN / nonCIN samples
# -----------------------------------------------------------------------------
source("signature_panels_overview_functions.R")

# Create a list for the clustering results
clustering_results_list = list()

# Analyse CIN / nonCIN samples independently
# NoCIN_no_cSV_prop = 0  # "CIN"
# NoCIN_no_cSV_prop = 1  # "nonCIN"
for (NoCIN_no_cSV_prop in c(0,1)) {
  
  # List for the results
  cluster_lists = list()
  
  # ---------------------------------------------------------------------------
  # Curate data
  # ---------------------------------------------------------------------------
  if (NoCIN_no_cSV_prop == 0) {
    # Specify the sample group
    sample_group = "CIN"
    
    # Get relevant data 
    df.all_data = 
      df.SDIC.SNVb_IDb[,c("SBS_burden", "ID_burden", "TMB", 
                          "log10TMB", "log10SNV", "log10Indel",
                          pathway_columns,
                          sigs.SBS,
                          sigs.ID,
                          "NoCIN_prop",
                          sigs.CN,
                          "no_SVprop",
                          sigs.SV)]
    
    # Rename the columns so they fit the legend data frames
    colnames(df.all_data) = gsub("_prop", "", colnames(df.all_data))
    colnames(df.all_data) = gsub("CX", "CN", colnames(df.all_data))
    
    # Select samples
    data_to_cluster = 
      df.all_data[((!is.na(df.all_data[,"NoCIN"]))
                   &(df.all_data[,"NoCIN"] == NoCIN_no_cSV_prop)
                   &(!is.na(df.all_data[,"no_SVprop"]))
                   &(df.all_data[,"no_SVprop"] == NoCIN_no_cSV_prop)),]
    
    # Filter out incomplete data rows
    data_to_cluster = 
      data_to_cluster[apply(data_to_cluster, 1, function(x) {
        return(!any(is.na(x)))
      }),,drop=F]
    
    # Consider only samples that do have a minimum 
    # Indel / SBS burden.
    data_to_cluster = 
      data_to_cluster[((data_to_cluster[,"SBS_burden"] >= 100)
                       &(!is.na(data_to_cluster[,"SBS_burden"]))),, drop=F]
    data_to_cluster = 
      data_to_cluster[((data_to_cluster[,"ID_burden"] >= 10)
                       &(!is.na(data_to_cluster[,"ID_burden"]))),, drop=F]
    
    # Remove features / columns for which all values are zero.
    data_to_cluster.cols_all_values_zero =
      colnames(data_to_cluster)[apply(data_to_cluster, 2, function(x) {
        return( all(x == 0) )
      })]
    data_to_cluster = 
      data_to_cluster[,!(colnames(data_to_cluster) %in% data_to_cluster.cols_all_values_zero),drop=F]
  
  } else if (NoCIN_no_cSV_prop == 1) {
    # Specify the sample group
    sample_group = "nonCIN"
    
    # Get relevant data
    df.all_data = 
      df.SDIC.SNVb_IDb[,c("SBS_burden", "ID_burden", "TMB", 
                          "log10TMB", "log10SNV", "log10Indel",
                          pathway_columns,
                          sigs.SBS,
                          sigs.ID,
                          "NoCIN_prop")]
    
    # Rename the columns so they fit the legend data frames
    colnames(df.all_data) = gsub("_prop", "", colnames(df.all_data))
    
    # Select samples
    data_to_cluster = 
      df.all_data[((!is.na(df.all_data[,"NoCIN"]))
                   &(df.all_data[,"NoCIN"] == NoCIN_no_cSV_prop)),]
    
    # Filter out incomplete data rows
    data_to_cluster = 
      data_to_cluster[apply(data_to_cluster, 1, function(x) {
        return(!any(is.na(x)))
      }),,drop=F]
    
    # Consider only samples that do have a minimum 
    # Indel / SBS burden.
    data_to_cluster = 
      data_to_cluster[((data_to_cluster[,"SBS_burden"] >= 100)
                       &(!is.na(data_to_cluster[,"SBS_burden"]))),, drop=F]
    data_to_cluster = 
      data_to_cluster[((data_to_cluster[,"ID_burden"] >= 10)
                       &(!is.na(data_to_cluster[,"ID_burden"]))),, drop=F]
    
    # Remove features / columns for which all values are zero.
    data_to_cluster.cols_all_values_zero =
      colnames(data_to_cluster)[apply(data_to_cluster, 2, function(x) {
        return( all(x == 0) )
      })]
    data_to_cluster = 
      data_to_cluster[,!(colnames(data_to_cluster) %in% data_to_cluster.cols_all_values_zero),drop=F]
    
  } else {
    stop(paste("[ERROR] This group is not defined.", sep=""))
  }
  
  # ---------------------------------------------------------------------------
  # Work on the sample group of interest
  message(paste("Working on clustering for samples: ", sample_group, sep=""))
  
  # ___________________________________________________________________________
  # ---------------------------------------------------------------------------
  # CREATE PANELS 
  # ---------------------------------------------------------------------------
  # List of panels
  list_of_panels = list()
  
  # ---------------------------------------------------------------------------
  # ADD PANEL: DENDROGRAM
  # ---------------------------------------------------------------------------
  list_of_panels[["Dendrogram"]] = 
    list(type="dendrogram",
         height=4,
         column=c(),
         color=c("#377eb8",
                 "pink",
                 "cyan2",
                 "chartreuse3",
                 "darkorange2",
                 "#6a3d9a",
                 "red4",
                 "blue",
                 "#4daf4a",
                 "#e41a1c",
                 "#fdbf6f",
                 "#b15928",
                 "#01665e",
                 "#c51b7d",
                 "#d73027"))

  # ---------------------------------------------------------------------------
  # ADD PANEL: SBS
  # ---------------------------------------------------------------------------
  list_of_panels[["SBS-96"]] = 
    list(type="stacked_barchart",
         height=3,
         column=intersect(colnames(data_to_cluster),
                          gsub("_prop", "", sigs.SBS)),
         column.percent=TRUE,
         color="../input_data/Legend_SBS.tsv",
         ylab=paste("Percent assigned to\n", "SBS type", sep=""))
  
  # ---------------------------------------------------------------------------
  # ADD PANEL: ID
  # ---------------------------------------------------------------------------
  list_of_panels[["ID-83"]] = 
    list(type="stacked_barchart",
         height=3,
         column=intersect(colnames(data_to_cluster),
                          gsub("_prop", "", sigs.ID)),
         column.percent=TRUE,
         color="../input_data/Legend_ID.tsv",
         ylab=paste("Percent assigned to\n", "ID type", sep=""))
  
  # ---------------------------------------------------------------------------
  # For CIN group
  # ---------------------------------------------------------------------------
  if (sample_group == "CIN") {
    # -------------------------------------------------------------------------
    # ADD PANEL: CN
    # -------------------------------------------------------------------------
    list_of_panels[["CN"]] = 
      list(type="stacked_barchart",
           height=3,
           column=intersect(colnames(data_to_cluster),
                            gsub("CX", "CN", gsub("_prop", "", sigs.CN))),
           column.percent=TRUE,
           color="../input_data/Legend_CN.tsv",
           ylab=paste("Percent assigned to\n", "CN type", sep=""))
    # ---------------------------------------------------------------------------
    # ADD PANEL: SV
    # ---------------------------------------------------------------------------
    list_of_panels[["SV"]] = 
      list(type="stacked_barchart",
           height=3,
           column=intersect(colnames(data_to_cluster),
                            gsub("_prop", "", sigs.SV)),
           column.percent=TRUE,
           color="../input_data/Legend_SV.tsv",
           ylab=paste("Percent assigned to\n", "SV type", sep=""))
  }
  
  # Collect the signatures from the panels
  cluster_data_columns_to_consider =
    intersect(colnames(data_to_cluster),
              as.character(c(unlist(list_of_panels[["SBS-96"]]["column"]),
                             unlist(list_of_panels[["ID-83"]]["column"]),
                             unlist(list_of_panels[["CN"]]["column"]),
                             unlist(list_of_panels[["SV"]]["column"]))))
  
  # Create a directory for the group analysis results
  results_dir.sample_group = paste(opt$results_dir, "/", sample_group, sep="")
  dir.create(results_dir.sample_group, showWarnings = FALSE)
  
  # Write this matrix out
  data_selected_cols = data_to_cluster[,cluster_data_columns_to_consider]
  
  # _____________________________________________________________________________
  # -----------------------------------------------------------------------------
  # Perform the analysis
  # -----------------------------------------------------------------------------
  cluster_distance="manhattan"
  cluster_method="ward.D2"
  
  # Create a directory for the results
  results_dir.clustering = paste(results_dir.sample_group, "/",
                                       cluster_method, "_", 
                                       cluster_distance,
                                       sep="")
  dir.create(results_dir.clustering, showWarnings = FALSE)
  
  # Get the colors
  cluster_colors = list_of_panels[["Dendrogram"]][["color"]]
  
  # Create a matrix for the layout
  layout_matrix = 
    matrix(NA, 
           ncol = 4,
           nrow = length(cluster_colors)-1,
           byrow = TRUE)
  colnames(layout_matrix) = c("nr_clusters", 
                              "silhouette_score_clusters_median",
                              "silhouette_score_clusters_min",
                              "silhouette_score_clusters_max")
  rownames(layout_matrix) = paste("NrClusters_", 2:length(cluster_colors), sep="")
  
  # ___________________________________________________________________________
  # ---------------------------------------------------------------------------   
  # Chosen parameters
  # ---------------------------------------------------------------------------
  results_files_path_write_data = TRUE
  verbose = TRUE
  cluster_data_center = TRUE
  cluster_data_scale = TRUE
  file_format = "pdf"
  
  #nr_clusters = 8
  for (nr_clusters in 2:length(cluster_colors))
  {
    message(paste("Working on number of clusters: ", nr_clusters, sep=""))
    
    list_of_panels[["Dendrogram"]][["color"]] =
      cluster_colors[1:nr_clusters]
    
    results_files_path = paste(results_dir.clustering, "/", 
                               sample_group,
                               "_nr_clusters_", 
                               nr_clusters,
                               sep="")
    
    # List in which all required results will be stored
    function_results_list = list()
    
    # ---------------------------------------------------------------------------
    # Make sure we only consider the columns we want to consider
    data_selected_cols.cluster_data_columns_to_consider = 
      data_selected_cols[,cluster_data_columns_to_consider]
    
    if ((verbose == TRUE) 
        &(!is.null(results_files_path))
        &(results_files_path_write_data == TRUE)) {
      message("Writing out the selected data file.")
      write_incl_rownames(data=data_selected_cols[,cluster_data_columns_to_consider],
                          col_name="Sample_Ids", 
                          filename=paste(results_files_path, 
                                         "data_selected_cols",
                                         "tsv",
                                         sep="."))
    }
    
    if (cluster_data_center | cluster_data_scale) {
      data_to_cluster = 
        scale(data_selected_cols.cluster_data_columns_to_consider,
              center=cluster_data_center,
              scale=cluster_data_scale)
    } else {
      data_to_cluster = data_selected_cols.cluster_data_columns_to_consider
    }
    
    # -------------------------------------------------------------------------
    # Check if there are any NAs
    data_to_cluster.cols_with_NAs = 
      colnames(data_to_cluster)[apply(data_to_cluster, 2, function(x) { 
        return(any(is.na(x)))
      } )]
    
    # Give some feedback to the user whether any columns / rows are problematic
    if (length(data_to_cluster.cols_with_NAs) > 0) {
      message(paste("[WARNING] The following columns contain NA values ",
                    "before clustering:" , 
                    data_to_cluster.cols_with_NAs, "\n",
                    sep=" "))
    }
    
    # -------------------------------------------------------------------------
    # Add which clustering parameters were used
    # -------------------------------------------------------------------------
    results_files_path = paste(results_files_path, '_CLUSTERED_using_', 
                               cluster_method, '_with_',
                               cluster_distance, '_distances', sep="")
    
    # -------------------------------------------------------------------------
    # Perform the analysis
    # -------------------------------------------------------------------------
    library(dendextend)
    
    # Calculate the distances
    d = dist(data_to_cluster, method = cluster_distance)
    
    # Perform the clustering based on the distances
    clustering = hclust(d, method = cluster_method)
    
    # Convert to a dendrogram
    dend = as.dendrogram(clustering)
    
    # Store the results
    function_results_list[["distances"]] = d
    function_results_list[["clustering"]] = clustering
    function_results_list[["dendrogram"]] = dend
    
    # -------------------------------------------------------------------------
    # Clustering Metrics
    # -------------------------------------------------------------------------
    # dev.off()
    if (!is.null(results_files_path))
    {
      if (file_format == "png") {
        png(paste(results_files_path, "_Silhouette.", file_format, sep=""), 
            height=20, 
            width=6, 
            res=300, 
            units="in") # we use inches, because pdf does this also per default
      } else if (file_format == "pdf") {
        pdf(paste(results_files_path, "_Silhouette.", file_format, sep=""), 
            height=20, 
            width=6, 
            useDingbats=F)
      } else { # DEFAULT
        message(paste("[INFO] File format '", file_format,
                      "' unknown. The default (pdf) will be used.", sep=""))
        pdf(paste(results_files_path, "_Silhouette.pdf", sep=""), 
            height=20, 
            width=6, 
            useDingbats=F)
      }
    }
    
    library(cluster)
    
    silhouette_results = 
      silhouette(cutree(function_results_list[["clustering"]],
                        length(list_of_panels[["Dendrogram"]][["color"]])), 
                 function_results_list[["distances"]])
    
    silhouette_results.summary = summary(silhouette_results)
    silhouette_results.clusters = 
      t(rbind(silhouette_results.summary[["clus.sizes"]], 
              silhouette_results.summary[["clus.avg.widths"]]))
    colnames(silhouette_results.clusters) = c("No. of Obs", 
                                              "Avg. Silh. Width")
    
    # Save the results
    function_results_list[["silhouette_results"]] = 
      list(silhouette_score_clusters=silhouette_results.clusters,
           silhouette_score_clusters_median=median(silhouette_results.clusters[,"Avg. Silh. Width"]),
           silhouette_score_clusters_min=min(silhouette_results.clusters[,"Avg. Silh. Width"]),
           silhouette_score_clusters_max=max(silhouette_results.clusters[,"Avg. Silh. Width"]))
    
    # Create the plot
    plot(silhouette_results, col="red")
    dev.off()
    
    # -------------------------------------------------------------------------
    # PREPARE the data for plotting
    # -------------------------------------------------------------------------
    # Sort the data accordingly
    df.plot.sorted = data_selected_cols[labels(dend),]
    
    # Create the clusters
    clusters = 
      cutree(function_results_list[["dendrogram"]], 
             k=length(list_of_panels[["Dendrogram"]][["color"]]), 
             order_clusters_as_data = FALSE)
    function_results_list[["clusters"]] = clusters
    
    # Create a dataframe for the clusters
    clusters.df = data.frame(leaf_id = names(clusters), cluster_nr = clusters)
    clusters.df[,"cluster_id"] = 
      paste("IMF", clusters.df[,"cluster_nr"], sep="")
    
    # Merge the clusters
    data_clustered = 
      merge(x=clusters.df,
            y=data_to_cluster,
            by.x="row.names",
            by.y="row.names",
            all.x=TRUE,
            all.y=TRUE)
    rownames(data_clustered) = data_clustered$Row.names
    data_clustered$Row.names <- NULL
    
    # Order as the input data
    function_results_list[["data_clustered"]] = data_clustered
    
    # Create the color branches
    function_results_list[["color_branches"]] = 
      color_branches(function_results_list[["dendrogram"]], 
                     col=list_of_panels[["Dendrogram"]][["color"]],
                     clusters=clusters)
    
    # Create new Index that fits the sorting
    xaxis = "index"
    df.plot.sorted[,xaxis] = 1:nrow(df.plot.sorted)
    
    # -------------------------------------------------------------------------
    # Write out the data
    # -------------------------------------------------------------------------
    # Specify the path
    data_files_path = paste(results_dir.clustering, "/", 
                            sample_group,
                            "_nr_clusters_", 
                            nr_clusters,  
                            sep="")
    # -------------------------------------------------------------------------
    # Panel definitions
    saveRDS(list_of_panels, 
            file = paste(data_files_path, "_panels.rds", sep=""))
    
    # -------------------------------------------------------------------------
    # Dendrogram
    den = function_results_list[["color_branches"]]
    hc = as.hclust(den)
    
    # Dendrogram structure
    write.csv(data.frame(merge1 = hc$merge[,1], 
                         merge2 = hc$merge[,2], 
                         height = hc$height), 
              paste(data_files_path, "_dend_structure.csv", sep=""), 
              row.names = FALSE)
    
    # Dendrogram groups
    clusters = function_results_list[["clusters"]]
    write.csv(data.frame(label = rep("", length(hc$labels)), 
                         cluster = clusters,
                         order = hc$order), 
              paste(data_files_path, "_dend_groups.csv", sep=""), 
              row.names = FALSE)

    # -------------------------------------------------------------------------
    # Panel data
    write.table(df.plot.sorted, 
                file=paste(data_files_path, "_data.csv", sep=""),
                sep=",", 
                quote=FALSE, 
                row.names=FALSE)
    
    # Add the results to the results list
    clustering_results_list[[paste(sample_group, ".", nr_clusters, "_clusters", sep="")]] = function_results_list
    
    # Add the average silhouette score
    layout_matrix[paste("NrClusters_", nr_clusters, sep=""),
                  "nr_clusters"] = nr_clusters
    layout_matrix[paste("NrClusters_", nr_clusters, sep=""),
                  "silhouette_score_clusters_median"] =
      function_results_list[["silhouette_results"]][["silhouette_score_clusters_median"]]
    layout_matrix[paste("NrClusters_", nr_clusters, sep=""),
                  "silhouette_score_clusters_min"] =
      function_results_list[["silhouette_results"]][["silhouette_score_clusters_min"]]
    layout_matrix[paste("NrClusters_", nr_clusters, sep=""),
                  "silhouette_score_clusters_max"] =
      function_results_list[["silhouette_results"]][["silhouette_score_clusters_max"]]
  }
  
  # Plot the cluster metrics
  pdf(paste(results_dir.clustering, "/", 
            sample_group,
            "_OVERVIEW.pdf", 
            sep=""), 
      height=12, 
      width=6, 
      useDingbats=F)
  par(mfrow = c(4, 1))
  plot(x=layout_matrix[,"nr_clusters"],
       xlab="Number of clusters",
       y=layout_matrix[,"silhouette_score_clusters_min"],
       ylab="Minimum cluster silhouette widths mean",
       col=cluster_colors[2:length(cluster_colors)],
       pch=19)
  abline(h=0)
  plot(x=layout_matrix[,"nr_clusters"],
       xlab="Number of clusters",
       y=layout_matrix[,"silhouette_score_clusters_median"],
       ylab="Median cluster silhouette widths mean",
       col=cluster_colors[2:length(cluster_colors)],
       pch=19)
  plot(x=layout_matrix[,"nr_clusters"],
       xlab="Number of clusters",
       y=layout_matrix[,"silhouette_score_clusters_max"],
       ylab="Maximum cluster silhouette widths mean",
       col=cluster_colors[2:length(cluster_colors)],
       pch=19)
  dev.off()
}

