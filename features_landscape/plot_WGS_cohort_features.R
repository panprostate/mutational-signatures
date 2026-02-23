# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Clean up
rm(list=ls())

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Inputs
# -----------------------------------------------------------------------------
BASE = "../"
INPUT_DIR = file.path(BASE,"input_data")
input_data = read.table(file.path(INPUT_DIR, '/WGS_cohort_features_data.csv'),
             h = TRUE, 
             sep = ",",
             as.is = T,
             check.names = FALSE,
             stringsAsFactors = FALSE)
input_panels = readRDS(file.path(INPUT_DIR, '/WGS_cohort_features_panels.rds'))

# Output directory
RESULTS_DIR = "../../results"

# -----------------------------------------------------------------------------
# Create the results directory
dir.create(RESULTS_DIR, showWarnings = FALSE)

# Plot path and file format
results_files_path=paste(RESULTS_DIR, "Fig1_panels", sep="/")
file_format="pdf"

# ___________________________________________________________________________
# -----------------------------------------------------------------------------
# CREATE FEATURES PLOT
# -----------------------------------------------------------------------------
# Source functions required for the plot
source("plot_WGS_cohort_features_functions.R")

# -----------------------------------------------------------------------------
# Specify plotting parameters
# -----------------------------------------------------------------------------
height_per_barchart_relative_to_feature_chart=2
margin_between_features=0.15
plot_height=8
plot_width=20
plot_legends=TRUE
verbose=TRUE

# Create the plot with the defined file format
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
# PLOT FIGURE LAYOUT
# ---------------------------------------------------------------------------
# Create a vector for the layout matrix
input_data.columns = c()
matrix.layout_vec = c()

# Add each panel to the layout
for (panel.idx in 1:length(names(input_panels))) {
  # Calculate the number of panels required 
  # (for the panel and the corresponding legend)
  panel.idx_legend_corrected = ((panel.idx-1)*2)+1
  
  # Get the panel specific variables
  panel.name = names(input_panels)[panel.idx]
  panel.type = input_panels[[panel.name]][["type"]]
  panel.height = input_panels[[panel.name]][["height"]]
  
  # Add the columns required for the plot
  panel.column = input_panels[[panel.name]][["column"]]
  input_data.columns = c(input_data.columns, panel.column)
  
  # Add the panels
  if (panel.type == "categorical") {
    # CATEGORICAL
    matrix.layout_vec = 
      c(matrix.layout_vec, 
        panel.idx_legend_corrected,          # panel
        panel.idx_legend_corrected+1)        # legend
  } else if (panel.type == "dotplot") {
    # DOTPLOT
    matrix.layout_vec = 
      c(matrix.layout_vec, 
        rep(c(panel.idx_legend_corrected,    # panel
              panel.idx_legend_corrected+1), # legend
            height_per_barchart_relative_to_feature_chart*panel.height))
  } else if (panel.type == "stacked_barchart") {
    # CATEGORICAL
    matrix.layout_vec = 
      c(matrix.layout_vec, 
        rep(c(panel.idx_legend_corrected,    # panel
              panel.idx_legend_corrected+1), # legend
            height_per_barchart_relative_to_feature_chart*panel.height))
  }  
}

# Create the plot layout
layout_matrix = 
  matrix(matrix.layout_vec, 
         ncol=2,
         byrow = TRUE)
layout(layout_matrix)

# ___________________________________________________________________________
# ---------------------------------------------------------------------------
# PLOT PANELS AND LEGENDS
# ---------------------------------------------------------------------------
# Create index
xaxis = "index"
input_data[,xaxis] = 1:nrow(input_data)

# ___________________________________________________________________________
# ---------------------------------------------------------------------------
# Plotting parameters
# ---------------------------------------------------------------------------
barplot_space = 0
barplot_inside = FALSE
mar=c(1,6,0,6)
mgp=c(3,1,0)
las=2
lwd=1

# ___________________________________________________________________________
# ---------------------------------------------------------------------------
# Create the PANELS
# ---------------------------------------------------------------------------
for (panel.idx in 1:length(names(input_panels))) {
  # Get the panel specific variables
  panel.name = names(input_panels)[panel.idx]
  panel.type = input_panels[[panel.name]][["type"]]
  panel.height = input_panels[[panel.name]][["height"]]
  panel.column = input_panels[[panel.name]][["column"]]
  panel.color = input_panels[[panel.name]][["color"]]
  
  if (panel.type == "categorical") {
    
    if (verbose == TRUE) {
      message(paste("[INFO] Working on '", panel.type, 
                    "' variable '", panel.name, 
                    "' using the data in column '", panel.column,
                    "'.", sep = ""))
    }
    
    # Read the feature of interest
    feat_oi = panel.column
    feat_oi.factor = factor(input_data[,feat_oi])
    feat_oi.integer = as.integer(feat_oi.factor)
    feat_oi.levels = levels(feat_oi.factor)
    feat_oi.nr_levels = length(feat_oi.levels)
    feat_oi.colors_df = color_panel_to_df(panel.color, 
                                          panel.levels=feat_oi.levels)
    # Create the subplot
    mar_feat = mar
    mar_feat[1] = margin_between_features
    mar_feat[3] = 0
    par(mar=mar_feat, 
        mgp=c(1,1,0), 
        las=las)
    barplot(rep(1,nrow(input_data)), 
            col = feat_oi.colors_df[input_data[,feat_oi],"color"], 
            xaxt="n",
            yaxt="n",
            border=NA)
    text(par("usr")[1] - 1, 5.5, adj = 1, labels = "dependent", xpd = TRUE)
    text(x=-20,y=0.5,
         labels = feat_oi,
         adj = 1,
         xpd = TRUE)
    
    # Create the legend
    plot.new()
    par(xpd=TRUE)
    legend(x='bottomleft',
           title="",
           legend=feat_oi.colors_df[,"level"],
           cex=1.0,
           col=feat_oi.colors_df[,"color"],
           ncol=nrow(feat_oi.colors_df),
           lty=0,
           pch=15,
           bg=par("bg"),
           bty="n",
           xpd=T)
    par(xpd=FALSE)
    
  } else if (panel.type == "dotplot") {
    
    if (verbose == TRUE) {
      message(paste("[INFO] Working on '", panel.type, 
                    "' variable '", panel.name, 
                    "'.", sep = ""))
    }
    
    # Create the list to plot
    list_to_plot = list()
    
    # Features to plot
    for (feature_nr in 1:length(panel.column))
    {
      # Get column name
      curr_column = panel.column[feature_nr]
      
      # Add feature    
      list_to_plot[[curr_column]] = 
        input_data[, c(xaxis, curr_column), drop=F]
    }
    
    # Create the dotplot
    mar_listplot = mar
    mar_listplot[3] = 1
    create_list_plot_plus_means(list_to_plot,
                                mar=mar_listplot,
                                mgp=mgp,
                                colors=panel.color,
                                cex_value=1.0,
                                cex_axis=1.0,
                                cex_lab=1.0,
                                cex_main=1.0,
                                lwd=lwd,
                                dot_type=input_panels[[panel.name]][["pch"]],
                                xlab="",
                                ylab=input_panels[[panel.name]][["ylab"]],
                                xaxt="n",
                                yaxt="s",
                                x_axis_df_col=1,
                                y_axis_df_col=2,
                                add_nr_of_data_points_to_legend=TRUE,
                                add_correlation_to_legend=FALSE,
                                additional_code_to_be_executed=paste('abline(h=0, lty=1, lwd=0.5, col="#969696");',
                                                                     'abline(h=1, lty=1, lwd=0.5, col="#969696");',
                                                                     'abline(h=2, lty=1, lwd=0.5, col="#969696");',
                                                                     'abline(h=3, lty=1, lwd=0.5, col="#969696");',
                                                                     'abline(h=4, lty=1, lwd=0.5, col="#969696");',
                                                                     'abline(h=5, lty=1, lwd=0.5, col="#969696");',
                                                                     sep=""),
                                axes_dims=FALSE)
    # Create the legend
    plot.new()
    par(xpd=TRUE)
    legend(x='topleft',
           title="",
           legend=names(list_to_plot),
           cex=1.0,
           col=panel.color,
           ncol=1,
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
    
    # If percentages should be plot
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
           legend=panel.color_df[,"level"],
           cex=1.0,
           col=panel.color_df[,"color"],
           ncol=3,
           lty=0,
           pch=15,
           bg=par("bg"),
           bty="n",
           xpd=T)
    par(xpd=FALSE)
  }
}

dev.off()  
