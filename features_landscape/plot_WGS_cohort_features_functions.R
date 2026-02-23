# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Function: color_panel_to_df
# -----------------------------------------------------------------------------
color_panel_to_df <- function(panel.color, panel.levels, verbose=TRUE)
{
  if (is.data.frame(panel.color)) {
    # -------------------------------------------------------------------------
    # COLOR DF provided
    # -------------------------------------------------------------------------
    feat_oi.colors_df = panel.color
    
  } else if (is.null(panel.color)) {
    # -------------------------------------------------------------------------
    # NULL provided
    # -------------------------------------------------------------------------
    library(RColorBrewer)
    
    # Assign colors
    if (length(panel.levels) > 9) {
      # Define which colors we want to use
      qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
      
      # Select only the schemes that we would like to take into account
      qual_col_pals = qual_col_pals[rownames(qual_col_pals) %in% 
                                      c("Accent", "Dark2", "Set1", "Set2"), ]
      
      col_vector = unique(unlist(mapply(brewer.pal, qual_col_pals$maxcolors, 
                                        rownames(qual_col_pals))))
      # sample colors
      feat_oi.colors = sample(col_vector, length(panel.levels))
      
      # Create the dataframe
      feat_oi.colors_df = 
        as.data.frame(
          matrix(c(panel.levels, 
                   feat_oi.colors),
                 byrow = FALSE,
                 nrow = length(panel.levels),
                 ncol = 2))
      colnames(feat_oi.colors_df) = c("level", "color")
      rownames(feat_oi.colors_df) = feat_oi.colors_df[,"level"]
      
    } else {
      # Define which colors we want to use
      qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
      
      # Select only the schemes that we would like to take into account
      qual_col_pals = qual_col_pals[rownames(qual_col_pals) %in% c("Set1"), ]
      
      col_vector = unique(unlist(mapply(brewer.pal, qual_col_pals$maxcolors, 
                                        rownames(qual_col_pals))))
      
      # sample colors
      feat_oi.colors = sample(col_vector, length(panel.levels))
      
      # Create the dataframe
      feat_oi.colors_df = 
        as.data.frame(
          matrix(c(panel.levels, 
                   feat_oi.colors),
                 byrow = FALSE,
                 nrow = length(panel.levels),
                 ncol = 2))
      colnames(feat_oi.colors_df) = c("level", "color")
      rownames(feat_oi.colors_df) = feat_oi.colors_df[,"level"]
      
    }
  } else if (is.character(panel.color)) {
    # Provided file path
    feat_oi.colors_df = 
      read.table(header=T,
                 panel.color,
                 sep="\t", comment.char="", quote = "\"", 
                 stringsAsFactors = F, as.is = T)
    # Set the rownames
    rownames(feat_oi.colors_df) = feat_oi.colors_df$level
  }
  
  # Return the colors
  return(feat_oi.colors_df)
}

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# FUNCTION: create_list_plot_plus_means
# -----------------------------------------------------------------------------
create_list_plot_plus_means <- function(list_to_plot,
                                        results_dir=NULL,
                                        file_name=NULL,
                                        plot_height=10,
                                        plot_width=10,
                                        mar=c(10,10,2,2),
                                        mgp=c(6,2,0),
                                        colors=NULL,
                                        colors_alpha=1.0,
                                        cex_value=1.0,
                                        cex_axis=1.0,
                                        cex_lab=1.0,
                                        cex_main=1.0,
                                        bty="n",
                                        lwd=1.0,
                                        dot_type=c(1),
                                        main_text='',
                                        xlab=NULL,
                                        ylab=NULL,
                                        xaxt="s",
                                        yaxt="s",
                                        x_axis_df_col=1,
                                        y_axis_df_col=2,
                                        legend_2_vs_plot_1_layout=NULL,
                                        legend_position=NULL,
                                        legend_bg_color=par("bg"),
                                        legend_inset=0.0,
                                        legend_cex=1.0,
                                        add_nr_of_data_points_to_legend=FALSE,
                                        add_correlation_to_legend=FALSE,
                                        width_of_rolling_window_for_y_axis_mean=NULL,
                                        colors_axis_mean=NULL,
                                        additional_code_to_be_executed=NULL,
                                        axes_dims=FALSE)
{
  # load library
  library(zoo)
  
  # create colors, if not specified
  if (is.null(colors))
    colors = rainbow(length(list_to_plot))
  
  if (is.null(colors_axis_mean)) {
    colors_axis_mean = colors
  }
  
  if (!is.null(colors_alpha)) {
    colors_transparent = makeTransparent(colors, alpha=colors_alpha)
  }
  
  # Create dot type vector
  # if not specified
  if (is.null(dot_type))
  {
    dot_type = rep(1, length(list_to_plot))
  } else if (length(dot_type) != length(list_to_plot)) {
    dot_type = rep(dot_type[1], length(list_to_plot))
  }
  
  # create the x-axis and y-axis labels
  # if not specified
  if (is.null(xlab)) {
    x_label = colnames(list_to_plot[[1]])[x_axis_df_col]
  } else {
    x_label = xlab
  }
  if (is.null(ylab)) {
    y_label = colnames(list_to_plot[[1]])[y_axis_df_col]
  } else {
    y_label = ylab
  }
  
  # get the legend labels
  legend_labels = names(list_to_plot)
  # add the number of data points to the legend labels
  if (add_nr_of_data_points_to_legend)
  {
    # add the number of data points per data set to the legend
    for (idx in 1:length(legend_labels))
    {
      # get the number of data points
      nr_of_data_points = dim(as.data.frame(list_to_plot[[idx]]))[1]
      # get the current sample name
      sample_name = legend_labels[idx]
      # create the new sample name
      sample_name_incl_nr_of_data_points = paste(sample_name, 
                                                 ", n = ", 
                                                 nr_of_data_points,
                                                 sep='')
      # add the new name to the legend labels
      legend_labels[idx] = sample_name_incl_nr_of_data_points
    }
  }  
  
  # add correlations to the legend labels
  if (add_correlation_to_legend)
  {
    # add the correlations per data set to the legend
    for (idx in 1:length(legend_labels))
    {
      # calculate the correlation
      corr = cor(list_to_plot[[idx]])[1,2]
      # get the current sample name
      sample_name = legend_labels[idx]
      # create the new sample name
      sample_name_incl_correlations = paste(sample_name, 
                                            ", r = ", 
                                            format(round(corr, 2), nsmall = 2),
                                            sep='')
      # add the new name to the legend labels
      legend_labels[idx] = sample_name_incl_correlations
    }
  }
  
  # get min and max axes values
  min_x=min(unlist(lapply(list_to_plot, function(x) (return(x[,x_axis_df_col])))), na.rm=TRUE)
  max_x=max(unlist(lapply(list_to_plot, function(x) (return(x[,x_axis_df_col])))), na.rm=TRUE)
  min_y=min(unlist(lapply(list_to_plot, function(x) (return(x[,y_axis_df_col])))), na.rm=TRUE)
  max_y=max(unlist(lapply(list_to_plot, function(x) (return(x[,y_axis_df_col])))), na.rm=TRUE)
  
  if (!is.null(axes_dims)) {
    # if the axes should have identical dimensions
    if (is.character(axes_dims)) {
      if (axes_dims == 'equal') {
        min_axis = min(min_x, min_y)
        max_axis = max(max_x, max_y)
        
        min_x=min_axis
        max_x=max_axis
        min_y=min_axis
        max_y=max_axis
      }
      
    } else if (is.list(axes_dims)) {
      # if the axis should have specified dimensions
      if ("xlim" %in% names(axes_dims)) {
        if (length(axes_dims[["xlim"]]) == 2) {
          min_x=axes_dims[["xlim"]][1]
          max_x=axes_dims[["xlim"]][2]
        } else {
          warning("The xlim specification did not have the expected number of dimensions. Please use a list having and entry 'xlim' that contains a vector of exactly to numbers c(1,2). The first is the xmin and the second the xmax.")
        }
      }
      
      if ("ylim" %in% names(axes_dims)) {
        if (length(axes_dims[["ylim"]]) == 2) {
          min_y=axes_dims[["ylim"]][1]
          max_y=axes_dims[["ylim"]][2]
        } else {
          warning("The ylim specification did not have the expected number of dimensions. Please use a list having and entry 'ylim' that contains a vector of exactly to numbers c(1,2). The first is the ymin and the second the ymax.")
        }
      }
    }
  }
  
  # -----------------------------------------------------------------------------
  # Create the plotting directory if it does not exist already.
  # If there is given a results dir, we write the plot into
  # a file
  if (!is.null(file_name))
  {
    if (!is.null(results_dir))
    {
      # create the directory if it does not exist
      dir.create(results_dir, showWarnings = FALSE)
    }
    # split the filename
    file_name.split = unlist(strsplit(x=file_name, split='.', fixed=TRUE))
    # create the file
    if ((length(file_name.split) > 1) & (tail(file_name.split, n=1) == "png")) {
      png(paste(results_dir, '/', file_name, sep=''), 
          height=plot_height, width=plot_width, res=300, units="in")
    } else if ((length(file_name.split) > 1) & (tail(file_name.split, n=1) == "pdf")) {
      pdf(paste(results_dir, '/', file_name, sep=''), 
          height=plot_height, width=plot_width, useDingbats=F)
    } else {
      pdf(paste(results_dir, '/', file_name, '.pdf', sep=''), 
          height=plot_height, width=plot_width, useDingbats=F)
    }
  }
  
  # ---------------------------------------------------------------------------
  # If requested, add the legend to an extra layout field
  if (!is.null(legend_2_vs_plot_1_layout))
  {
    layout(matrix(legend_2_vs_plot_1_layout, ncol=length(legend_2_vs_plot_1_layout), byrow = TRUE))
  }
  
  # create the plot
  par(mar=mar, mgp=mgp)
  plot(list_to_plot[[1]], 
       main = main_text,
       xlab = x_label,
       ylab = y_label,
       xaxt=xaxt,
       yaxt=yaxt,
       xlim = c(min_x, max_x), 
       ylim = c(min_y, max_y), 
       lwd=lwd,
       bty=bty,
       pch=dot_type[1],
       col=colors_transparent[1],
       cex.axis=cex_axis,
       cex.lab=cex_lab,
       cex.main=cex_main,
       cex=cex_value)
  
  # Add the rolling mean for the y-axis (if required)
  if (!is.null(width_of_rolling_window_for_y_axis_mean)) {
    plt.data = as.data.frame(list_to_plot[[1]])
    plt.data[,"mean"] = 
      rollmean(plt.data[,2], k=width_of_rolling_window_for_y_axis_mean, fill = list(NA, NULL, NA))
    lines(x=plt.data[,1],
          y=plt.data[,"mean"],
          col=colors_axis_mean[1])
  }
  
  # plot the rest of the data
  if (length(list_to_plot) > 1)
  {
    for (idx in 2:length(list_to_plot))
    {
      par(new=T)
      plot(list_to_plot[[idx]], 
           main='',
           yaxt="n", ylab="", xaxt="n", xlab="", bty="n",
           xlim = c(min_x, max_x), 
           ylim = c(min_y, max_y), 
           lwd=lwd,
           pch=dot_type[idx],
           col=colors_transparent[idx],
           cex=cex_value)
      if (!is.null(width_of_rolling_window_for_y_axis_mean)) {
        plt.data = as.data.frame(list_to_plot[[idx]])
        plt.data[,"mean"] = 
          rollmean(plt.data[,2], k=width_of_rolling_window_for_y_axis_mean, fill = list(NA, NULL, NA))
        lines(x=plt.data[,1],
              y=plt.data[,"mean"],
              col=colors_axis_mean[idx])
      }
      
    }
  }
  
  # Add additional features to the plot, if required
  if (!is.null(additional_code_to_be_executed))
  {
    eval(parse(text=additional_code_to_be_executed))
  }
  
  # Create legend and place it 
  # if specified 
  if (!is.null(legend_position))
  {
    if (!is.null(legend_2_vs_plot_1_layout))
    {
      plot.new()
      par(xpd=TRUE)
    }
    
    # create a legend  
    legend(
      x = legend_position, 
      legend = legend_labels, 
      cex = legend_cex, 
      col = colors,
      lwd = lwd,
      pch = dot_type,
      lty=c(0,0),
      bg = legend_bg_color,
      inset = legend_inset,
      xpd=T)
  }
  
  # Close file, if created
  if (!is.null(results_dir))
  {
    dev.off();
  }
}

# _____________________________________________________________________________
# -----------------------------------------------------------------------------
# Function: makeTransparent
# -----------------------------------------------------------------------------
makeTransparent <- function(..., alpha=0.5) {
  
  if(alpha<0 | alpha>1) {
    stop("[ERROR] The alpha parameter must be between 0 and 1.")
  }
  
  alpha = floor(255*alpha)  
  newColor = col2rgb(col=unlist(list(...)), alpha=FALSE)
  
  .makeTransparent = function(col, alpha) {
    rgb(red=col[1], green=col[2], blue=col[3], alpha=alpha, maxColorValue=255)
  }
  
  newColor = apply(newColor, 2, .makeTransparent, alpha=alpha)
  
  return(newColor)
  
}
