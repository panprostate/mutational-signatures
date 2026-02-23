# _____________________________________________________________________________
# -----------------------------------------------------------------------------
rm(list=ls())

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------
BASE = ".."
INPUT_DIR = file.path(BASE,"input_data")
input_panels = readRDS(file.path(INPUT_DIR, '/signature_and_dend_plot_panels.rds'))
input_dend_structure = 
  read.csv(file.path(INPUT_DIR, '/signature_dendrogram.csv'))
input_dend_groups = 
  read.csv(file.path(INPUT_DIR, '/signature_groups.csv'))
input_data =
  as.matrix(read.table(file.path(INPUT_DIR, '/signature_panels.csv'),
                       h = TRUE,
                       sep = ",",
                       as.is = T,
                       check.names = FALSE,
                       stringsAsFactors = FALSE))
# -----------------------------------------------------------------------------
# Outputs
RESULTS_DIR = "../../results"
# Specify the plot file path and format
results_files_path = paste(RESULTS_DIR, "/Fig4ab", sep="")
file_format = "pdf"

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Create the results directory
# -----------------------------------------------------------------------------
dir.create(RESULTS_DIR, showWarnings = FALSE)

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Plotting parameters
# -----------------------------------------------------------------------------
# Plot height and width
plot_height = 8
plot_width = 20

# Specify further plotting parameters
height_per_barchart_relative_to_feature_chart = 2
margin_between_features = 0.15
barplot_space = 0
barplot_inside = FALSE
mar = c(1,6,0,6)
mgp = c(3,1,0)
las = 2
lwd = 1
verbose = TRUE

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Source the functions file
# -----------------------------------------------------------------------------
source("signature_panels_overview_functions.R")

# ___________________________________________________________________________
# ---------------------------------------------------------------------------
# Create the plot
# ---------------------------------------------------------------------------
if (!is.null(results_files_path))
{
  if (file_format == "png") {
    png(paste(results_files_path, ".", file_format, sep=""), 
        height=plot_height, 
        width=plot_width, 
        res=300, 
        units="in")
  } else if (file_format == "pdf") {
    pdf(paste(results_files_path, ".", file_format, sep=""), 
        height=plot_height, 
        width=plot_width, 
        useDingbats=F)
  } else { # DEFAULT
    message(paste("[INFO] File format '", file_format,
                  "' unknown. The default (pdf) will be used.", sep=""))
    pdf(paste(results_files_path, ".pdf", sep=""), 
        height=plot_height, 
        width=plot_width, 
        useDingbats=F)
  }
}

# ___________________________________________________________________________
# ---------------------------------------------------------------------------
# FIGURE LAYOUT
# ---------------------------------------------------------------------------
# Create the vectors for the layout matrix
data_to_plot.columns = c()
matrix.layout_vec = c()

# Add each panel to the layout
#panel.idx = 1
for (panel.idx in 1:length(names(input_panels))) {
  panel.idx_legend_corrected = ((panel.idx-1)*2)+1
  panel.name = names(input_panels)[panel.idx]
  panel.type = input_panels[[panel.name]][["type"]]
  panel.height = input_panels[[panel.name]][["height"]]
  panel.column = input_panels[[panel.name]][["column"]]
  data_to_plot.columns = c(data_to_plot.columns, panel.column)
  
  if (panel.type == "stacked_barchart") {
    matrix.layout_vec = 
      c(matrix.layout_vec, 
        rep(c(panel.idx_legend_corrected,
              panel.idx_legend_corrected+1),
            height_per_barchart_relative_to_feature_chart*panel.height))
  } else if (panel.type == "dendrogram") {
    matrix.layout_vec = 
      c(matrix.layout_vec, 
        rep(c(panel.idx_legend_corrected,
              panel.idx_legend_corrected+1),
            height_per_barchart_relative_to_feature_chart*panel.height))
  }
}

# Plot layout
layout_matrix = 
  matrix(matrix.layout_vec, 
         ncol = 2,
         byrow = TRUE)
layout(layout_matrix)

# ___________________________________________________________________________
# ---------------------------------------------------------------------------
# PANELS
# ---------------------------------------------------------------------------
#panel.idx = 1
for (panel.idx in 1:length(names(input_panels))) {
  panel.name = names(input_panels)[panel.idx]
  panel.type = input_panels[[panel.name]][["type"]]
  panel.height = input_panels[[panel.name]][["height"]]
  panel.column = input_panels[[panel.name]][["column"]]
  panel.color = input_panels[[panel.name]][["color"]]
  
  if (panel.type == "dendrogram") {
    
    # Create the plot
    mar_dend = mar
    mar_dend[1] = 1
    mar_dend[3] = 2
    par(mar=mar_dend, mgp=mgp, las=las)
    
    # Create dendrogram from files
    library(dendextend)
    hc = list(merge = as.matrix(input_dend_structure[,1:2]),
              height = input_dend_structure$height,
              labels = input_dend_groups$label,
              order = input_dend_groups$order)
    class(hc) = "hclust"
    dend = as.dendrogram(hc)
    cluster_nr = length(unique(input_dend_groups$cluster))
    dend = color_branches(dend, 
                          k = cluster_nr, 
                          col = input_panels[["Dendrogram"]][["color"]])
    
    plot(dend, leaflab="none")
    
    # Create a new plot for the legend
    plot.new()
    
    # Get the cluster numbers
    cluster_numbers = unique(input_dend_groups$cluster)
    cluster_size = as.numeric(table(input_dend_groups$cluster))
    cluster_names = paste("Cluster-", cluster_numbers, 
                          " (", cluster_size, ")", sep="")
    
    # Create the legend
    par(xpd=TRUE)
    legend(x='bottomleft',
           title="",
           legend=cluster_names,
           cex=1.0,
           col=panel.color[as.numeric(cluster_numbers)],
           ncol=2,
           lty=0,
           pch=15,
           bg=par("bg"),
           bty="n",
           xpd=T)
    par(xpd=FALSE)
    
  } else if (panel.type == "stacked_barchart") {
    
    if (verbose == TRUE) {
      message(paste("[INFO] Working on '", panel.type, 
                    "' variable '", panel.name, 
                    "'.", sep = ""))
    }
    
    # Read in the parameters
    panel.column = input_panels[[panel.name]][["column"]]
    panel.column.percent = input_panels[[panel.name]][["column.percent"]]
    panel.color_df = color_panel_to_df(panel.color, 
                                       panel.levels=NULL)
    
    # ---------------------------------------------------------------------
    # Plot percentage / fraction
    if (panel.column.percent) {
      
      # Calculate the fractions
      df_to_plot = 
        prop.table(as.matrix(input_data[,panel.column,drop=F]), margin = 1)
      
      # Calculate the percentages and transform the matrix so we can plot it
      df_to_plot = t(df_to_plot)*100
    } else {
      df_to_plot = t(input_data[,panel.column,drop=F])
    }
    
    # Create the plot
    par(mar=mar, mgp=mgp, las=las)
    barplot(df_to_plot,
            col = panel.color_df[rownames(df_to_plot),"color"],
            ylab = input_panels[[panel.name]][["ylab"]],
            space=barplot_space,
            xaxt="n",
            border=NA)
    
    # Create the legend
    plot.new()
    par(xpd=TRUE)
    legend(x='topleft',
           title="",
           legend=panel.color_df[rownames(df_to_plot),"level"],
           cex=1.0,
           col=panel.color_df[rownames(df_to_plot),"color"],
           ncol=2,
           lty=0,
           pch=15,
           bg=par("bg"),
           bty="n",
           xpd=T)
    par(xpd=FALSE)
  }
}

dev.off()
