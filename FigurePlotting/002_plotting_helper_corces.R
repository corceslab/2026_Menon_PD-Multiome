# Script for formatting help for figures

library(ComplexHeatmap)
library(circlize)
library(ggrastr)
library(ggplot2)
library(magrittr)

#------------------------------------------------------
# CorcesLab_PlottingHelperFunctions.R
# Plotting helpers, many of which were stripped from ArchRx
#------------------------------------------------------


#' ggplot2 default theme for Corces Lab
#'
#' This function returns a ggplot2 theme that is black borded with black font.
#' 
#' @param color color of text and lines of the plot
#' @param base_size the size of the font for the axis labels
#' @param base_line_size the line width for most lines
#' @param base_rect_size the line width for rectangular boxes
#' @param axis_title_size the font size of the axis title
#' @param plot_title_size the font size of the plot title
#' @param plot_margin_cm the margin around the plot in centimeters
#' @param legend_text_size 0.75*base_size
#' @param legend_position the placement of the legend in the plot
#' @param axis_tick_length_mm axis tick length in mm
#' @param rotate_x_axis_text_90 Boolean value indicating whether to rotate the x-axis text by 90 degrees
#' @param rotate_y_axis_text_90 Boolean value indicating whether to rotate the y-axis text by 90 degrees
#' @export
themeCorcesPubs <- function(color = "black",
                            base_size = 5.25, 
                            base_line_size = 0.5,
                            base_rect_size = 0.5,
                            axis_title_size = 6,
                            plot_title_size = 7,
                            plot_margin_cm = 0.5,
                            legend_text_size = 6,
                            legend_position = "bottom",
                            axis_tick_length_mm = 0.5,
                            rotate_x_axis_text_90 = FALSE,
                            rotate_y_axis_text_90 = FALSE){
  theme <- theme(
    text = element_text(color = color, size = base_size),
    axis.text = element_text(color = color, size = base_size), 
    axis.title = element_text(color = color, size = axis_title_size),
    plot.title = element_text(color = color, size = plot_title_size),
    plot.margin = unit(c(plot_margin_cm,plot_margin_cm,plot_margin_cm,plot_margin_cm), "cm"),
    panel.background = element_rect(fill = "transparent", colour = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = color, size = (4/3) * base_rect_size * as.numeric(grid::convertX(grid::unit(1, "points"), "mm"))),
    axis.ticks.length = unit(axis_tick_length_mm, "mm"), 
    axis.ticks = element_line(color = color, size = base_line_size * (4/3) * as.numeric(grid::convertX(grid::unit(1, "points"), "mm"))),
    legend.key = element_rect(fill = "transparent", colour = NA),
    legend.text = element_text(color = color, size = legend_text_size),
    legend.background = element_rect(fill = "transparent"),
    legend.box.background = element_rect(fill = "transparent"),
    legend.position = legend_position,
    strip.text = element_text(size = base_size, color="black"),
    plot.background = element_rect(fill = "transparent", color = NA)
  )
  if(rotate_x_axis_text_90){
    theme <- theme %+replace% theme(axis.text.x = element_text(angle = 90, hjust = 1))
  }
  if(rotate_y_axis_text_90){
    theme <- theme %+replace% theme(axis.text.y = element_text(angle = 90, vjust = 1))
  }
  return(theme)
}

#' ggplot2 default theme for Corces Lab
#'
#' This function returns a ggplot2 theme that is black borded with black font.
#' 
#' @param color color of text and lines of the plot
#' @param base_size the size of the font for the axis labels
#' @param base_line_size the line width for most lines
#' @param base_rect_size the line width for rectangular boxes
#' @param axis_title_size the font size of the axis title
#' @param plot_title_size the font size of the plot title
#' @param plot_margin_cm the margin around the plot in centimeters
#' @param legend_text_size 0.75*base_size
#' @param legend_position the placement of the legend in the plot
#' @param axis_tick_length_mm axis tick length in mm
#' @param rotate_x_axis_text_90 Boolean value indicating whether to rotate the x-axis text by 90 degrees
#' @param rotate_y_axis_text_90 Boolean value indicating whether to rotate the y-axis text by 90 degrees
#' @export
themeCorcesRegular <- function(color = "black",
                               base_size = 10, 
                               base_line_size = 0.5,
                               base_rect_size = 0.5,
                               axis_title_size = 12,
                               plot_title_size = 14,
                               plot_margin_cm = 1,
                               legend_text_size = 10,
                               legend_position = "bottom",
                               axis_tick_length_mm = 1,
                               rotate_x_axis_text_90 = FALSE,
                               rotate_y_axis_text_90 = FALSE){
  theme <- theme(
    text = element_text(color = color, size = base_size),
    axis.text = element_text(color = color, size = base_size), 
    axis.title = element_text(color = color, size = axis_title_size),
    plot.title = element_text(color = color, size = plot_title_size),
    plot.margin = unit(c(plot_margin_cm,plot_margin_cm,plot_margin_cm,plot_margin_cm), "cm"),
    panel.background = element_rect(fill = "transparent", colour = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = color, size = (4/3) * base_rect_size * as.numeric(grid::convertX(grid::unit(1, "points"), "mm"))),
    axis.ticks.length = unit(axis_tick_length_mm, "mm"), 
    axis.ticks = element_line(color = color, size = base_line_size * (4/3) * as.numeric(grid::convertX(grid::unit(1, "points"), "mm"))),
    legend.key = element_rect(fill = "transparent", colour = NA),
    legend.text = element_text(color = color, size = legend_text_size),
    legend.background = element_rect(fill = "transparent"),
    legend.box.background = element_rect(fill = "transparent"),
    legend.position = legend_position,
    strip.text = element_text(size = base_size, color="black"),
    plot.background = element_rect(fill = "transparent", color = NA)
  )
  if(rotate_x_axis_text_90){
    theme <- theme %+replace% theme(axis.text.x = element_text(angle = 90, hjust = 1))
  }
  if(rotate_y_axis_text_90){
    theme <- theme %+replace% theme(axis.text.y = element_text(angle = 90, vjust = 1))
  }
  return(theme)
}

#taken from https://stackoverflow.com/questions/11883844/inserting-a-table-under-the-legend-in-a-ggplot2-histogram
#' @param a.gplot a ggplot object
ggGetLegend <- function(a.gplot){ 
  tmp <- ggplot_gtable(ggplot_build(a.gplot)) 
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box") 
  legend <- tmp$grobs[[leg]] 
  legend
} 


#' List of palettes to be used in plots
#' @export
std_palettes <- list(
  
  #Many of the palettes here were originally implemented by others
  #Note all palettes in continous should contain discrete but not vice versa
  #Ordered to be a discrete palette ie colors are ordered to be optimal if selected 1,2,3,4,5,6 not just left to right...
  
  #---------------------------------------------------------------
  # Primarily Discrete Palettes
  #---------------------------------------------------------------
  
  #100-colors
  choir = c(  "1"="#00CCE3","2"="#F8A100","3"="#E81AEF","4"="#F56900","5"="#6560FF","6"="#00D456","7"="#A25AFF","8"="#C1D400","9"="#E58CCC","10"="#1990FF",
              "11"="#00DEA3","12"="#FF5B4B","13"="#F7D823","14"="#3BA833","15"="#AEA9FF","16"="#FF9C88","17"="#7DA6CC","18"="#CB8251","19"="#61BBFF","20"="#FF4CF9",
              "21"="#8B7CFF","22"="#A99900","23"="#FCB467","24"="#FB798C","25"="#83DD00","26"="#D98AF7","27"="#67D4D9","28"="#08A38E","29"="#8099FF","30"="#24B167",
              "31"="#DBAA00","32"="#FF3FAD","33"="#D2C0CA","34"="#888DB2","35"="#8D9D63","36"="#E934FF","37"="#33C100","38"="#E0BFA1","39"="#21ADFD","40"="#86D582",
              "41"="#FFA2D9","42"="#FFB703","43"="#9DCCC6","44"="#C078C1","45"="#F88800","46"="#9FD362","47"="#A876EB","48"="#B4908B","49"="#FF6C69","50"="#6693DE",
              "51"="#E2B0FD","52"="#AD8EA8","53"="#93AC00","54"="#E37847","55"="#E368FB","56"="#ECB5D8","57"="#789F33","58"="#3AA2AA","59"="#F3B19C","60"="#CCC482",
              "61"="#34DBC9","62"="#B486E1","63"="#C39131","64"="#FF7D4A","65"="#7F9F87","66"="#FF9BF3","67"="#0899D0","68"="#CCB0DB","69"="#7DD6B9","70"="#EABD7F",
              "71"="#FC76AE","72"="#D97C9E","73"="#75C7E4","74"="#5EA157","75"="#A5D300","76"="#FF00FF","77"="#6A99C5","78"="#66D100","79"="#979177","80"="#E08500",
              "81"="#EA53C2","82"="#BAC0FA","83"="#C3C4AE","84"="#9785C6","85"="#6BAE00","86"="#A78D60","87"="#EA4974","88"="#3AEF83","89"="#D168CC","90"="#B77E7B",
              "91"="#77C65D","92"="#E2D452","93"="#FFB6C9","94"="#A2B3CC","95"="#C660A2","96"="#616DFF","97"="#FF9240","98"="#9B9CA3","99"="#7DE3FF","100"="#FF69A3"),
  
  #20-colors
  stallion = c("1"="#D51F26","2"="#272E6A","3"="#208A42","4"="#89288F","5"="#F47D2B", "6"="#FEE500","7"="#8A9FD1","8"="#C06CAB","19"="#E6C2DC",
               "10"="#90D5E4", "11"="#89C75F","12"="#F37B7D","13"="#9983BD","14"="#D24B27","15"="#3BBCA8", "16"="#6E4B9E","17"="#0C727C", "18"="#7E1416","9"="#D8A767","20"="#3D3D3D"),
  
  calm = c("1"="#7DD06F", "2"="#844081", "3"="#688EC1", "4"="#C17E73", "5"="#484125", "6"="#6CD3A7", "7"="#597873","8"="#7B6FD0", "9"="#CF4A31", "10"="#D0CD47",
           "11"="#722A2D", "12"="#CBC594", "13"="#D19EC4", "14"="#5A7E36", "15"="#D4477D", "16"="#403552", "17"="#76D73C", "18"="#96CED5", "19"="#CE54D1", "20"="#C48736"),
  
  kelly = c("1"="#FFB300", "2"="#803E75", "3"="#FF6800", "4"="#A6BDD7", "5"="#C10020", "6"="#CEA262", "7"="#817066", "8"="#007D34", "9"="#F6768E", "10"="#00538A",
            "11"="#FF7A5C", "12"="#53377A", "13"="#FF8E00", "14"="#B32851", "15"="#F4C800", "16"="#7F180D", "17"="#93AA00", "18"="#593315", "19"="#F13A13", "20"="#232C16"),
  
  #16-colors
  bear = c("1"="#faa818", "2"="#41a30d","3"="#fbdf72", "4"="#367d7d",  "5"="#d33502", "6"="#6ebcbc", "7"="#37526d",
           "8"="#916848", "9"="#f5b390", "10"="#342739", "11"="#bed678","12"="#a6d9ee", "13"="#0d74b6",
           "14"="#60824f","15"="#725ca5", "16"="#e0598b"),
  
  #15-colors
  iron_man = c("9"='#371377',"3"='#7700FF',"2"='#9E0142',"10"='#FF0080', "14"='#DC494C',"12"="#F88D51","1"="#FAD510","8"="#FFFF5F","4"='#88CFA4',
               "13"='#238B45',"5"="#02401B", "7"="#0AD7D3","11"="#046C9A", "6"="#A2A475", "15"='grey35'),
  
  #12-colors
  paired = c("9"="#A6CDE2","1"="#1E78B4","3"="#74C476","12"="#34A047","11"="#F59899","2"="#E11E26",
             "10"="#FCBF6E","4"="#F47E1F","5"="#CAB2D6","8"="#6A3E98","6"="#FAF39B","7"="#B15928"),
  
  #11-colors
  grove = c("11"="#1a1334","9"="#01545a","1"="#017351","6"="#03c383","8"="#aad962","2"="#fbbf45","10"="#ef6a32","3"="#ed0345","7"="#a12a5e","5"="#710162","4"="#3B9AB2"),
  
  #7-colors
  summer_night = c("1"="#2a7185", "2"="#a64027", "3"="#fbdf72","4"="#60824f","5"="#9cdff0","6"="#022336","7"="#725ca5"),
  
  #---------------------------------------------------------------
  # Primarily Continuous Palettes
  #---------------------------------------------------------------
  #10-colors
  horizon = c("1"='#000075',"4"='#2E00FF', "6"='#9408F7', "10"='#C729D6', "8"='#FA4AB5', "3"='#FF6A95', "7"='#FF8B74', "5"='#FFAC53', "9"='#FFCD32', "2"='#FFFF60'),
  #9-colors
  horizon_extra =c("1"="#000436","4"="#021EA9","6"="#1632FB","8"="#6E34FC","3"="#C732D5","9"="#FD619D","7"="#FF9965","5"="#FFD32B","2"="#FFFC5A"),
  viridis = c("1"="#352A86","2"="#343DAE","3"="#0262E0","4"="#1389D2","5"="#2DB7A3","6"="#A5BE6A","7"="#F8BA43","8"="#F6DA23","9"="#F8FA0D"),
  samba_night = c("6"='#1873CC',"2"='#1798E5',"8"='#00BFFF',"5"='#4AC596',"1"='#00CC00',"4"='#A2E700',"9"='#FFFF00',"7"='#FFD200',"3"='#FFA500'), #buencolors
  solar_extra = c("5"='#3361A5', "7"='#248AF3', "1"='#14B3FF', "8"='#88CEEF', "9"='#C1D5DC', "4"='#EAD397', "3"='#FDB31A',"2"= '#E42A2A', "6"='#A31D1D'),  #buencolors
  white_purple = c("9"='#f7fcfd',"6"='#e0ecf4',"8"='#bfd3e6',"5"='#9ebcda',"2"='#8c96c6',"4"='#8c6bb1',"7"='#88419d',"3"='#810f7c',"1"='#4d004b'),
  white_blue = c("9"='#fff7fb',"6"='#ece7f2',"8"='#d0d1e6',"5"='#a6bddb',"2"='#74a9cf',"4"='#3690c0',"7"='#0570b0',"3"='#045a8d',"1"='#023858'),
  white_red = c("1"="white", "2"="red"),
  #7-colors
  green_blue = c("4"='#e0f3db',"7"='#ccebc5',"2"='#a8ddb5',"5"='#4eb3d3',"3"='#2b8cbe',"6"='#0868ac',"1"='#084081'),
  
  #6-colors
  beach = c("4"="#87D2DB","1"="#5BB1CB","6"="#4F66AF","3"="#F15F30","5"="#F7962E","2"="#FCEE2B"),
  
  #5-colors
  captain = c("1"="grey","2"="#A1CDE1","3"="#12477C","4"="#EC9274","5"="#67001E"),
  coolwarm = c("1"="#4858A7", "4"="#788FC8", "5"="#D6DAE1", "3"="#F49B7C", "2"="#B51F29"),
  zissou = c("1"="#3B9AB2", "4"="#78B7C5", "3"="#EBCC2A", "5"="#E1AF00", "2"="#F21A00"), #wesanderson
  darjeeling = c("1"="#FF0000", "2"="#00A08A", "3"="#F2AD00", "4"="#F98400", "5"="#5BBCD6"), #wesanderson
  rushmore = c("1"="#E1BD6D", "5"="#EABE94", "2"="#0B775E", "4"="#35274A" , "3"="#F2300F"), #wesanderson
  fireworks = c("5"="white","2"="#2488F0","4"="#7F3F98","3"="#E22929","1"="#FCB31A")
)

#' Optimized discrete color palette
#'
#' This function assesses the number of inputs and returns a tailored color palette for aesthetics
#' @param set continuous palette name or number
#' @param values is a vector containing the sample names used in the plot which will be given a color
#' @param reverse return reversed values
#' @param returnStructure return structure palette
#' @param error throw error instead of warning when getting colors beyond the palette
#' @export
paletteDiscrete <- function(set = "stallion", values, reverse = FALSE, returnStructure = FALSE, error = FALSE){
  
  #check
  if(is.numeric(set)){
    stopifnot(set > 0 & set <= length(std_palettes))
    name <- names(std_palettes)[set]
  }else{
    stopifnot(set %in% names(std_palettes))
    name <- set
  }
  
  n <- length(unique(values))
  pal <- std_palettes[[set]]
  pal_ordered <- pal[gtools::mixedsort(names(pal))] #mixed sort gets 1,2,3,4...10,11,12
  
  if(n > length(pal_ordered)){
    if(error){
      stop("length of unique values greater than palette!")
    }else{
      warning("length of unique values greater than palette, interpolating...")
      #since there are more than we supplied the goal is to interpolate and its important to interpolate in the order of the continous?
      pal_out <- colorRampPalette(pal)(n)
    }
  }else{
    pal_out <- pal_ordered[seq_len(n)]
  }
  
  if(reverse){
    pal_out <- rev(pal_out)
  }
  
  names(pal_out) <- unique(values)
  
  if(returnStructure){
    out <- base::structure(pal_out, class = "palette", name = name)
  }else{
    out <- pal_out
  }
  
  return(out)
  
}

#' Continuous Color Palette
#'
#' @param set continuous palette name or number
#' @param n number for gradient
#' @param reverse return reversed values
#' @param returnStructure return structure palette
#' @export
paletteContinuous <- function(set = "solar_extra", n = 256, reverse = FALSE, returnStructure = FALSE){
  
  #check
  if(is.numeric(set)){
    stopifnot(set > 0 & set <= length(std_palettes))
  }else{
    stopifnot(set %in% names(std_palettes))
  }
  
  pal <- std_palettes[[set]]
  pal_out <- colorRampPalette(pal)(n)
  
  if(reverse){
    pal_out <- rev(pal_out)
  }
  
  if(returnStructure){
    out <- base::structure(pal_out, class = "palette", name = name)
  }else{
    out <- pal_out
  }
  
  return(out)
  
}

#' Function to create color bar scale in heatmaps!
#'
#' This function returns heatmap color schemes used
#' @param to matrix for heatmap for dimensions
#' @param from matrix for heatmap for dimensions
#' @param step matrix for heatmap for dimensions
#' @param set matrix for heatmap for dimensions
#' @export
#'
circlizeColors <- function(to, from, step, set = "solar_extra"){
  
  vector = seq(to,from,step)
  
  col = circlize::colorRamp2(vector, paletteContinuous(set = set, n = length(vector)))
  
  return(col)
  
}

#' ColorMapAnnotation
#'
#' @param colData DataFrame format
#' @param customAnno custom annotations in a dataframe format where 1st column is name of column in colData, 2nd is id in the column, 3rd is the color
#' @param discreteSet set for discrete values see std_palettes
#' @param continuousSet set for continuous values see std_palettes
#' @export

colorMapAnno <- function(colData, customAnno = NULL, discreteSet = "stallion", continuousSet = "solar_extra"){
  
  discreteCols <- sapply(colData,function(x) !is.numeric(x))
  
  if(!is.null(customAnno)){
    
    colorMap <- lapply(seq_along(discreteCols),
                       function(x){
                         if(discreteCols[x]){
                           colors <- paletteDiscrete(values = colData[[names(discreteCols[x])]], set = discreteSet)
                           names(colors) <- unique(colData[[names(discreteCols[x])]])
                           attr(colors, "discrete") <- TRUE
                         }else{
                           colors <- paletteContinuous(set = continuousSet)
                           attr(colors, "discrete") <- FALSE
                         }
                         
                         if(length(which(customAnno[,1] %in% names(discreteCols[x]))) > 0){
                           if(length(which(customAnno[,2] %in% names(colors))) > 0){
                             customAnnox <- customAnno[which(customAnno[,2] %in% names(colors)),]
                             colors[which(names(colors) %in% customAnnox[,2])] <- paste0(customAnnox[match(names(colors),customAnnox[,2]),3])
                           }
                         }
                         
                         return(colors)
                         
                       })
    
    names(colorMap) <- colnames(colData)
    
    return(colorMap)
    
    
  }else{
    
    
    colorMap <- lapply(seq_along(discreteCols),
                       function(x){
                         if(discreteCols[x]){
                           colors <- paletteDiscrete(values = colData[[names(discreteCols[x])]], set = discreteSet)
                           names(colors) <- unique(colData[[names(discreteCols[x])]])
                           attr(colors, "discrete") <- TRUE
                         }else{
                           colors <- paletteContinuous(set = continuousSet)
                           attr(colors, "discrete") <- FALSE
                         }
                         return(colors)
                       })
    
    names(colorMap) <- colnames(colData)
    
    return(colorMap)
  }
  
}


#' GG Plot One to One Heatscatter
#'
#' @param x A numeric vector containing the x-axis values for each point.
#' @param y A numeric vector containing the y-axis values for each point.
#' @param color A numeric/categorical vector used to determine the coloration for each point.
#' @param discrete A boolean value indicating whether the supplied data is discrete (`TRUE`) or continuous (`FALSE`).
#' @param discreteSet The name of a custom palette from `ArchRPalettes` to use for categorical/discrete color.
#' This argument is only used if `discrete` is set to `TRUE`.
#' @param continuousSet The name of a custom palette from `ArchRPalettes` to use for numeric color.
#' This argument is only used if `discrete` is set to `FALSE`.
#' @param labelMeans A boolean value indicating whether the mean of each categorical/discrete color should be labeled.
#' @param pal A custom palette used to override discreteSet/continuousSet for coloring vector.
#' @param colorDensity A boolean value indicating whether the density of points on the plot should be indicated by color.
#' If `TRUE`, continuousSet is used as the color palette.
#' @param size The numeric size of the points to be plotted.
#' @param xlim A numeric vector of two values indicating the lower and upper bounds of the x-axis on the plot.
#' @param ylim A numeric vector of two values indicating the lower and upper bounds of the y-axis on the plot.
#' @param extend A numeric value indicating the fraction to extend the x-axis and y-axis beyond the maximum and minimum
#' values if `xlim` and `ylim` are not provided. For example, 0.05 will extend the x-axis and y-axis by 5 percent on each end.
#' @param xlabel The label to plot for the x-axis.
#' @param ylabel The label to plot for the y-axis.
#' @param title The title of the plot.
#' @param randomize A boolean value indicating whether to randomize the order of the points when plotting.
#' @param seed A numeric seed number for use in randomization.
#' @param alpha A number indicating the transparency to use for each point. See `ggplot2` for more details.
#' @param baseSize The base font size (in points) to use in the plot.
#' @param ratioYX The aspect ratio of the x and y axes on the plot.
#' @param labelType The type of label to use. Must be either "ggrepel" or "shadowtext"
#' @param bgColor The background color of the plot.
#' @param fgColor The foreground color of the plot.
#' @param labelSize The numeric font size of labels.
#' @param addFit A string indicating the method to use for adding a fit/regression line to the plot (see `ggplot2::geom_smooth()` methods).
#' If set to `NULL`, no fit/regression line is added.
#' @param nullColor The color to use for points that have a null value
#' @param rastr A boolean value that indicates whether the plot should be rasterized using `ggrastr`. This does not rasterize
#' lines and labels, just the internal portions of the plot.
#' @param dpi The resolution in dots per inch to use for the plot.
#' @export
ggPlotPoint <- function(x, y, color = NULL, discrete = TRUE, discreteSet = "stallion", 
                        continuousSet = "solar_extra", labelMeans = FALSE, pal = NULL, colorDensity = FALSE,
                        size = 2, xlim = NULL, ylim = NULL, extend = 0.05, xlabel = "x", ylabel = "y", title = "", 
                        randomize = FALSE, seed = 1, alpha = 1, baseSize = 12, ratioYX = 1, 
                        labelType = "ggrepel", bgColor = "white", fgColor = NULL, labelSize = 3,
                        addFit = NULL, nullColor = "lightGrey", rastr = FALSE, dpi = 300){
  
  stopifnot(is.numeric(x))
  stopifnot(is.numeric(y))
  
  if(randomize){
    set.seed(seed)
    idx <- sample(seq_along(x), length(x))
  }else{
    idx <- seq_along(x)
  }
  
  df <- data.frame(x = x, y = y)
  if (is.null(xlim)) {
    xlim <- range(x) %>% extendrange(f = extend)
  }
  if (is.null(ylim)) {
    ylim <- range(y) %>% extendrange(f = extend)
  }
  ratioXY <- ratioYX * diff(xlim)/diff(ylim)
  
  #Plot
  library(ggplot2)
  
  if (is.null(color) & !colorDensity) {
    
    p <- ggplot(df[idx,], aes(x = x, y = y)) + coord_equal(ratio = ratioXY, xlim = xlim, 
                                                           ylim = ylim, expand = F) + xlab(xlabel) + ylab(ylabel) + 
      ggtitle(title) + themeCorcesRegular(base_size = baseSize)
    
    if(rastr){
      require(ggrastr)
      p <- p + geom_point_rast(size = size, raster.dpi = dpi, alpha = alpha, color = nullColor)
    }else{
      p <- p + geom_point(size = size, alpha = alpha, color = nullColor)
    }
    
  }else {
    if(colorDensity){
      discrete <- FALSE
      df <- getDensity(x, y, n = 100, sample = NULL) #change
      df <- df[order(df$density), ,drop=FALSE]
      df$color <- df$density
    }else if(discrete){
      stopifnot(length(color) == nrow(df))
      df$color <- factor(color, levels = sort(unique(color)))
    }else {
      stopifnot(length(color) == nrow(df))
      df$color <- color
    }
    p <- ggplot(df[idx,], aes(x = x, y = y, color = color)) +  coord_equal(ratio = ratioXY, xlim = xlim, 
                                                                           ylim = ylim, expand = F) + xlab(xlabel) + ylab(ylabel) + 
      ggtitle(title) + themeCorcesRegular(base_size = baseSize)
    
    if(rastr){
      require(ggrastr)
      p <- p + geom_point_rast(size = size, raster.dpi = dpi, alpha = alpha)
    }else{
      p <- p + geom_point(size = size, alpha = alpha)
    }
    
    if (discrete) {
      if (!is.null(pal)) {
        p <- p + scale_color_manual(values = pal)
      }else {
        p <- p + scale_color_manual(values = paletteDiscrete(set = discreteSet, 
                                                             values = sort(unique(color))))
      }
      if (labelMeans) {
        dfMean <- split(df, df$color) %>% lapply(., function(x) {
          data.frame(x = mean(x[, 1]), y = mean(x[, 2]), 
                     color = x[1, 3])
        }) %>% Reduce("rbind", .)
        
        if(tolower(labelType) == "repel" | tolower(labelType) == "ggrepel"){
          
          if(!is.null(fgColor)){
            p <- p + ggrepel::geom_label_repel(data = dfMean, aes(x, y, label = color), color = fgColor, size = labelSize)
          }else{
            p <- p + ggrepel::geom_label_repel(data = dfMean, aes(x, y, label = color), size = labelSize)
          }
          
        }else if(tolower(labelType) == "shadow" | tolower(labelType) == "shadowtext"){
          
          if(!is.null(fgColor)){
            p <- p + geom_shadowtext(data = dfMean, aes(x, y, label = color), color = fgColor, bg.colour = bgColor, size = labelSize)
          }else{
            p <- p + geom_shadowtext(data = dfMean, aes(x, y, label = color), bg.colour = bgColor, size = labelSize)
          }
          
        }else{
          stop("Error unrecognized label type!")
        }
      }
    }
    else {
      if (!is.null(pal)) {
        p <- p + scale_colour_gradientn(colors = pal)
      }else {
        p <- p + scale_colour_gradientn(colors = paletteContinuous(set = continuousSet))
      }
    }
  }
  if (!is.null(addFit)) {
    p <- p + geom_smooth(data = df, aes(color = NULL), method = addFit, 
                         color = "black") + ggtitle(paste0(title, "\nPearson = ", 
                                                           round(cor(df$x, df$y), 3), "\nSpearman = ", round(cor(df$x, 
                                                                                                                 df$y, method = "spearman"), 3)))
  }
  return(p)
}

#' GG Plot One to One Heatscatter
#'
#' @param x x
#' @param y y
#' @param size geom_point size
#' @param alpha geom_point alpha
#' @param xlabel xlabel
#' @param ylabel ylabel
#' @param title ggtitle
#' @param min xmin quantile [0,1]
#' @param max xmax quantile [0,1]
#' @param nPlot number of points to plot
#' @param nKernel n for MASS::kde2d default = 100
#' @param baseSize base_font size default is 12
#' @param pal continuous color palette to use
#' @export
#'
ggPlotOneToOne <- function (x, y, nPlot = 100 * 10^3, 
                            nKernel = 100, size = 2, 
                            xlabel = "x", ylabel = "y", title = "Sample Correlation", 
                            min = 0.1, max = 0.9999, 
                            densityMax = 0.95, extend = 0.05, 
                            alpha = 1, baseSize = 12, 
                            pal = paletteContinuous(set = "viridis")){
  
  #Check is Numeric
  stopifnot(is.numeric(x))
  stopifnot(is.numeric(y))
  
  #Check for NA
  idx <- which(!is.na(x) & !is.na(y) & !is.infinite(x) & !is.infinite(y))
  x <- x[idx]
  y <- y[idx]
  
  #Ratio X/Y
  lim <- quantile(c(x, y), c(min, max)) %>% extendrange(f = extend)
  ratioXY <- diff(lim)/diff(lim)
  
  #Calculate Correlations
  pearson <- round(cor(x, y, method = "pearson", use = "complete"), 3)
  spearman <- round(cor(x, y, method = "spearman", use = "complete"), 3)
  title <- sprintf("%s \nPearson = %s , Spearman = %s", title, pearson, spearman)
  
  #Get Density
  message("adding denisty...")
  df <- getDensity(x, y, n = nKernel, sample = nPlot) #change
  df <- df[order(df[, "density"]), ]
  
  #GGPlot
  message("plotting...")
  gg <- ggPlotPoint(
    x = df$x, 
    y = df$y, 
    color = df$density, 
    pal = pal,
    xlabel = xlabel,
    ylabel = ylabel,
    discrete = FALSE, 
    xlim = lim, 
    ylim = lim, 
    size = size, 
    alpha = alpha, 
    title = title, 
    baseSize = baseSize
  ) + geom_abline(slope = 1, intercept = 0, lty = "dashed")
  return(gg)
}

#' sample matrix or vector
#'
#' @param x data
#' @param n num sample
#' @param type v = vector, c = column, r = row
#' @export
#'
nSample <- function(x, n, type="v"){
  if(type=="v"){
    if(length(x) > n){
      s <- x[sample(seq_along(x),n)]
    }else{
      s <- x
    }
  }else if(type=="c"){
    if(ncol(x) > n){
      s <- x[,sample(seq_len(ncol(x)),n),drop=F]
    }else{
      s <- x
    }
  }else if(type=="r"){
    if(nrow(x) > n){
      s <- x[sample(seq_len(nrow(x)),n),,drop=F]
    }else{
      s <- x
    }
  }else{
    stop(paste0("type ",type," unrecognized..."))
  }
  return(s)
}

#modified from http://slowkow.com/notes/ggplot2-color-by-density/
getDensity <- function(x, y, n = 100, sample = NULL, densityMax = 0.95){
  df <- data.frame(x=x,y=y)
  dens <- MASS::kde2d(x = x, y = y, n = n)
  ix <- findInterval(x, dens$x)
  iy <- findInterval(y, dens$y)
  ii <- cbind(ix, iy)
  df$density <- dens$z[ii]
  df$density[df$density > quantile(unique(df$density),densityMax)] <- quantile(unique(df$density),densityMax) #make sure the higher end doesnt bias colors
  if(!is.null(sample)){
    df <- nSample(df,sample,type="r")
  }
  return(df)
}

#' GG Histogram
#' @param x vector of numeric values
#' @param xlabel xlabel
#' @param addDensity add density? default TRUE
#' @param bins bins default = 20
#' @param baseSize base_size of theme
#' @param ylabel ylabel
#' @param histFill fill of histogram
#' @param histColor color of histogram
#' @param densityColor color of density
#' @param densityFill color of density
#' @param size width of lines in hist and density
#' @param histAlpha hist alpha
#' @param densityAlpha density alpha
#' @param ylabel ylabel
#' @export
#'
ggPlotHistogram <- function(x, xlabel = "values", ylabel = NULL, 
                            addDensity = TRUE, bins = 20, baseSize = 14,
                            histFill = "#3B9AB2", histColor = NA,
                            densityFill = "#3B9AB2", densityColor = "#3B9AB2", title = "",
                            size = 1.25, histAlpha = 0.85, densityAlpha = 0.15, ratioYX = 0.8){
  
  stopifnot(is.numeric(x))
  
  #Initialize dataframe
  df <- data.frame(y = x)
  
  if(is.null(ylabel)){
    ylabel = "Density"
  }
  
  stats_title <- sprintf("%s\nMin = %s, Median = %s, Max = %s\nMean = %s, Sd = %s", title,
                         round(min(df$y,na.rm=T),2),round(median(df$y,na.rm=T),2),round(max(df$y,na.rm=T),2),
                         round(mean(df$y,na.rm=T),2),round(sd(df$y,na.rm=T),2))
  
  p <- ggplot(df, aes(y)) + 
    geom_density(fill = densityFill, color = NA, alpha = densityAlpha, size = size) + 
    geom_histogram(aes(y = ..density..), bins = bins, fill= histFill, color= histColor, size = size, alpha = histAlpha)+
    stat_density(color = densityColor, position="identity",geom="line",size=size) +
    themeCorcesRegular(base_size = baseSize) +
    xlab(xlabel) + ylab(ylabel) +
    ggtitle(stats_title)
  
  #Build and get data info
  data <-  ggplot_build(p)$data[[2]]
  xlim <- range(df$y) %>% extendrange(f=0.1)
  ylim <- c(0, max(data$y)*1.1)
  ratioXY <- ratioYX * diff(xlim)/diff(ylim) 
  p <- p + coord_equal(ratio=ratioXY, xlim=xlim, ylim=ylim, expand=F)
  
  return(p)
  
}

#' GG BarPlot
#' @param x categorical values to each y value
#' @param y numeric values
#' @param xlabel xlabel
#' @param ylabel ylabel
#' @param flip_coord flip coordinates?
#' @param base_size base_size of theme
#' @param fill fill 
#' @param color color 
#' @param size size of barplot lines
#' @export
#'
ggPlotBarplot <- function(x, y, base_size = 12, flip_coord = TRUE, xlabel = NULL, ylabel = NULL, fill="#3B9AB2", color = "black", size = 1, title = ""){
  
  stopifnot(!is.numeric(x))
  stopifnot(is.numeric(y))
  
  #Initialize dataframe
  df <- data.frame(x = x, y = y)
  
  if(flip_coord){
    p <- ggplot(df, aes(reorder(x,rev(1:nrow(df))), y)) + coord_flip()
  }else{
    p <- ggplot(df, aes(x, y))
  }
  
  p <- p + geom_bar(stat="identity", fill=fill, color=color, size = size) +
    scale_y_continuous(expand = c(0, 0)) + geom_text(aes(y=max(df$y)*1.1, label=""))
  
  if(!is.null(xlabel)){
    p <- p + xlab(xlabel)
  }
  
  if(!is.null(ylabel)){
    p <- p + ylab(ylabel)
  }
  
  stats_title <- sprintf("%s\nMin = %s, Median = %s, Max = %s\nMean = %s, Sd = %s", title,
                         round(min(df$y,na.rm=T),2),round(median(df$y,na.rm=T),2),round(max(df$y,na.rm=T),2),
                         round(mean(df$y,na.rm=T),2),round(sd(df$y,na.rm=T),2))
  
  
  p <- p + themeCorcesRegular(base_size = base_size) +
    ggtitle(stats_title)
  
  return(p)
  
}

#' GG BoxPlot
#' 
#' @param x categorical values to each y value
#' @param y numeric values
#' @param xlabel xlabel
#' @param ylabel ylabel
#' @param base_size base_size of theme
#' @param size size of barplot lines
#' @param pal color palette see paletteDiscrete for examples
#' @export
#'
ggPlotBoxplot <- function(x, y, base_size = 12, xlabel = NULL, ylabel = NULL, size = 1, title = "", pal = paletteDiscrete(x, set = "stallion")){
  
  stopifnot(!is.numeric(x))
  stopifnot(is.numeric(y))
  
  names(y) <- x
  me = round(mean(stats::aggregate(y~names(y), FUN=mean)[,2]),2)
  sd = round(sd(stats::aggregate(y~names(y), FUN=mean)[,2]),2)
  min = round(min(y),2)
  max = round(max(y),2)
  df <- data.frame(x,y)
  
  p <- ggplot(df, aes_string(x = "x", y = "y", color = "x")) + geom_boxplot(size=size, outlier.size = 0, outlier.stroke = 0) +
    geom_jitter(width = 0.2) +
    scale_color_manual(values = pal, guide=FALSE) +
    themeCorcesRegular(rotate_x_axis_text_90 = TRUE)+
    ggtitle(sprintf("%s\nMin = %s \nMean of Group Means = %s +- %s \nMax = %s", title, min, me, sd, max))
  
  if(!is.null(xlabel)){
    p <- p + xlab(xlabel)
  }
  
  if(!is.null(ylabel)){
    p <- p + ylab(ylabel)
  }
  
  return(p)
  
}

#' GG Violin Plot
#' 
#' @param x categorical values to each y value
#' @param y numeric values
#' @param xlabel xlabel
#' @param ylabel ylabel
#' @param base_size base_size of theme
#' @param size size of barplot lines
#' @param pal color palette see paletteDiscrete for examples
#' @export
#'
ggPlotViolin <- function (x, y, base_size = 12, xlabel = NULL, ylabel = NULL, points = FALSE,
                          size = 1, title = "", pal = paletteDiscrete(x, set = "stallion")) {
  stopifnot(!is.numeric(x))
  stopifnot(is.numeric(y))
  names(y) <- x
  me = round(mean(stats::aggregate(y ~ names(y), FUN = mean)[, 2]), 2)
  sd = round(sd(stats::aggregate(y ~ names(y), FUN = mean)[, 2]), 2)
  min = round(min(y), 2)
  max = round(max(y), 2)
  df <- data.frame(x, y)
  p <- ggplot(df, aes_string(x = "x", y = "y", color = "x")) + 
    geom_violin(aes_string(fill="x"), alpha = 0.35) +
    geom_boxplot(size = size, outlier.size = 0, outlier.stroke = 0, fill = NA) + 
    scale_color_manual(values = pal, guide = FALSE) + 
    scale_fill_manual(values = pal, guide = FALSE) + 
    themeCorcesRegular(rotate_x_axis_text_90 = TRUE) +
    ggtitle(title)
  
  if(points){
    p <- p + geom_jitter(width = 0.2)
  }
  
  if (!is.null(xlabel)) {
    p <- p + xlab(xlabel)
  }
  if (!is.null(ylabel)) {
    p <- p + ylab(ylabel)
  }
  return(p)
}

#' GG Bar Chart
#' @param y vector of categorical values
#' @param x group information for y
#' @param type percent or frequency
#' @param pal color palette see paletteDiscrete for examples
#' @export
#'
ggPlotBarChart <- function(y, x = rep("x", length(y)), type = "percent", pal = paletteDiscrete(y,set="stallion")){
  
  stopifnot(!is.numeric(x))
  stopifnot(!is.numeric(y))
  
  if(is.factor(y)){
    y <- droplevels(y)
  }
  
  df <- data.frame(x,y)
  
  s <- lapply(split(df,df$x),function(x){
    r <- reshape2::melt(table(x$y))
    r[,3] <- round(100*r[,2]/sum(r[,2]),2)
    r[,4] <- x$x[1]
    colnames(r) <- c("Var","value","percent","group")
    return(r)
  }) %>% Reduce("rbind",.)
  
  if(tolower(type)=="percent"){
    p <- ggplot(s, aes(group,y=percent,group=group)) + 
      geom_bar(stat = "identity", aes(fill = Var), color = "black") +
      themeCorcesRegular(legend_position = "right") +
      scale_y_continuous(lim = c(0,105), expand = c(0,0)) +
      scale_fill_manual(values = pal) +
      ylab("percent (%)") 
  }else{
    max_val <- lapply(split(s, s$group),function(x) sum(x$value)) %>% unlist %>% max
    p <- ggplot(s, aes(group,y=value,group=group)) + 
      geom_bar(stat = "identity", aes(fill = Var), color = "black") +
      themeCorcesRegular(legend_position = "right") +
      scale_y_continuous(lim = c(0,max_val*1.25), expand = c(0,0)) +
      scale_fill_manual(values = pal) +
      ylab("Frequency")    
  }
  return(p)
  
}

#' GG Pie Chart
#' @param x vector of values
#' @param pal color palette see paletteDiscrete for examples
#' @export
ggPlotPiechart <- function(x, pal = paletteDiscrete(x,set="stallion")){
  
  stopifnot(!is.numeric(x))
  df <- reshape2::melt(table(x))
  df[,3] <- paste0(df[,1], " (", round(100*df[,2]/sum(df[,2]),2), "%)")
  colnames(df) <- c("type","freq", "type_percent")
  
  names(pal) <- NULL
  
  p <- ggplot(df, aes(x="",freq,fill=type_percent)) +
    geom_bar(stat="identity", color = "black") +
    coord_polar("y", start=0) + theme_void() + 
    scale_fill_manual(values = pal) +
    theme(legend.text = element_text(color = "black",size = 13),
          legend.title = element_text(color = "black",size = 13))
  
  return(p)
  
}

#' Align GG Plots
#' @param ... ggplots
#' @param sizes sizes are a vector or list of values for each ggplot ie c(1,1) for two plots
#' @param type v,vertical or h,horizontal
#' @export
#'
ggAlignPlots <- function(..., sizes, type = "v"){
  
  #http://stackoverflow.com/a/21503904
  pl <- list(...)
  ## test that only passing plots
  stopifnot(do.call(all, lapply(pl, inherits, "gg")))
  gl <- lapply(pl, ggplotGrob)
  
  #if ncols do not match fill with empty gtables_add_cols
  if(type == "v" | type == "vertical"){
    maxCol <- max(unlist(lapply(gl, ncol)))
    gl <- lapply(gl, function(x){
      while(ncol(x) < max(maxCol)){
        x <- gtable::gtable_add_cols(x, unit(1, "null"))
      }
      return(x)
    })
  }
  
  combined <- Reduce(function(x, y)
    if(type == "v" | type == "vertical"){
      gtable:::rbind_gtable(x,y,"first")
    }else{
      gtable:::cbind_gtable(x,y,"first")
    }, gl[-1], gl[[1]])
  
  if(type == "v" | type == "vertical"){
    combined$widths <- do.call(grid::unit.pmax, lapply(gl, "[[", "widths"))
    #remove vertical spaces from background layout
    combined$heights[combined$layout$t[grepl("background", combined$layout$name)][-1]] <- grid::unit(rep(0,length(combined$heights[combined$layout$t[grepl("background", combined$layout$name)][-1]])), "cm")
    if(!missing(sizes)){
      sList <- lapply(seq_along(gl), function(x){
        orig <- gl[[x]]$heights[gl[[x]]$layout$t[grepl("panel", gl[[x]]$layout$name)]]
        new <- rep(sizes[[x]]/length(orig),length(orig))
        return(new)
      })
      s <- grid::unit(unlist(sList), "null")
      combined$heights[combined$layout$t[grepl("panel", combined$layout$name)]] <- s
    }
  }else if(type == "h" | type == "horizontal"){
    combined$heights <- do.call(grid::unit.pmax, lapply(gl, "[[", "heights"))
    if(!missing(sizes)){
      sList <- lapply(seq_along(gl), function(x){
        orig <- gl[[x]]$widths[gl[[x]]$layout$l[grepl("panel", gl[[x]]$layout$name)]]
        new <- rep(sizes[[x]]/length(orig),length(orig))
        return(new)
      })
      s <- grid::unit(unlist(sList), "null")
      combined$widths[combined$layout$l[grepl("panel", combined$layout$name)]] <- s
    }
  }else{
    stop("Unrecognized type ", type)
  }
  grid::grid.newpage()
  grid::grid.draw(combined)
  
}


#Helpers for complexheatmap --------------------------------------------------------------------------
color_map_for_complex_heatmap <- function(colorMap, colData){
  colorMap <- colorMap[which(names(colorMap) %in% colnames(colData))]
  colorMap_ch <- lapply(seq_along(colorMap), function(x){
    if(attr(colorMap[[x]],"discrete")){
      color_x <- colorMap[[x]]
    }else{
      vals <- colData[[names(colorMap)[x]]][!is.na(colData[[names(colorMap)[x]]])]
      s <-  seq(min(vals), max(vals), length.out = length(colorMap[[x]]))
      color_x <- circlize::colorRamp2(s, colorMap[[x]])
    }
    if(any(is.na(names(color_x)))){
      names(color_x)[is.na(names(color_x))] <- paste0("NA",seq_along(names(color_x)[is.na(names(color_x))]))
    }
    return(color_x)
  })
  names(colorMap_ch) <- names(colorMap)
  return(colorMap_ch)
}

check_show_legend <- function(colorMap, max_discrete = 30){
  show <- lapply(seq_along(colorMap), function(x){
    if(attr(colorMap[[x]],"discrete") && length(unique(colorMap[[x]])) > max_discrete){
      sl <- FALSE
    }else{
      sl <- TRUE
    }
    return(sl)
  }) %>% unlist
  names(show) <- names(colorMap)
  return(show)
}

#' Simple Nice Lookng Heatmap Using Complex Heatmap
#' @param mat matrix
#' @param scale convert to Z-scores
#' @param limits min max limits of whats plotting
#' @param colData column data to plot onto heatmap
#' @param color continuous color palette
#' @param clusterCols cluster columns?
#' @param clusterRows cluster rows?
#' @param colorMap a list of color mappings for each or a subset of columns in colData
#' @param useRaster use rastering for heatmap
#' @param rasterDevice see ComplexHeatmap
#' @param rasterQuality resolution of raster default = 5
#' @param split a vector of groupings that will split the rows of heatmap (must be equal to nrow(mat))
#' @param fontsize font size for font on heatmap
#' @param name name that will be by the colorbar
#' @param draw draw the heatmap?
#' @param borderColor border color for each element
#' @param padding padding (cm) to the heatmap ie adding white space so that the final plot doesnt cutoff
#' @export
simpleHeatmap <- function(
    mat, 
    scale = FALSE,
    limits = c(-2,2),
    colData = NULL, 
    color = paletteContinuous(set = "solar_extra", n = 100),
    clusterCols = TRUE,
    clusterRows = FALSE,
    labelCols = FALSE,
    labelRows = FALSE,
    colorMap = NULL,
    useRaster = TRUE,
    rasterQuality = 5,
    split = NULL,
    fontsize = 6,
    showRowDendrogram = FALSE,
    showColDendrogram = FALSE,
    customRowLabel = NULL,
    customRowLabelIDs = NULL,
    customColLabel = NULL,
    customColLabelIDs = NULL,
    customLabelWidth = 0.75,
    rasterDevice = "png",
    padding = 45,
    borderColor = NA,
    draw = TRUE,
    name = ""){
  
  #Packages
  suppressPackageStartupMessages(require(ComplexHeatmap))
  suppressPackageStartupMessages(require(circlize))
  
  #Z-score
  if (scale) {
    message("Scaling Matrix...")
    mat <- rowZscores(mat, lim = F)
    name <- paste0(name," Z-Scores")
  }
  
  #Get A Color map if null
  if (is.null(colorMap)) {
    colorMap <- colorMapAnno(colData)
  }
  
  #Prepare ColorMap format for Complex Heatmap
  if (!is.null(colData)){
    colData = data.frame(colData)
    colorMap <- color_map_for_complex_heatmap(colorMap, colData) #change
    showLegend <- check_show_legend(colorMap[match(names(colorMap), colnames(colData))]) #change
  }else {
    colorMap <- NULL
    showLegend <- NULL
  }
  
  #Prepare Limits if needed
  breaks <- NULL
  if (!is.null(limits)) {
    mat[mat > max(limits)] <- max(limits)
    mat[mat < min(limits)] <- min(limits)
    breaks <- seq(min(limits), max(limits), length.out = length(color))
    color <- circlize::colorRamp2(breaks, color)
  }
  
  #Annotation Heatmap
  if(!is.null(colData) & !is.null(customColLabel)){
    message("Adding Annotations...")
    if(is.null(customColLabelIDs)){
      customColLabelIDs <- colnames(mat)[customRowLabel]
    }
    ht1Anno <- HeatmapAnnotation(
      df = colData,
      col = colorMap, 
      show_legend = showLegend,
      show_annotation_name = TRUE,
      gp = gpar(col = "NA"),
      annotation_legend_param =
        list(
          nrow = min(10, max(round(nrow(colData)/10), 1))
        ),
      link = column_anno_link(
        at = customColLabel, labels = customColLabelIDs),
      width = unit(customLabelWidth, "cm") + max_text_width(customColLabelIDs)
      
    )
  }else if(!is.null(colData)){
    message("Adding Annotations...")
    ht1Anno <- HeatmapAnnotation(
      df = colData,
      col = colorMap, 
      show_legend = showLegend,
      show_annotation_name = TRUE,
      gp = gpar(col = "NA"),
      annotation_legend_param =
        list(
          nrow = min(10, max(round(nrow(colData)/10), 1))
        )
    )
  }else if(is.null(colData) & !is.null(customColLabel)){
    if(is.null(customColLabelIDs)){
      customColLabelIDs <- colnames(mat)[customRowLabel]
    }
    message("Adding Annotations...")
    ht1Anno <- HeatmapAnnotation(
      link = column_anno_link(
        at = customColLabel, labels = customColLabelIDs),
      width = unit(customLabelWidth, "cm") + max_text_width(customColLabelIDs)
    )
  }else{
    ht1Anno <- NULL
  }
  
  message("Preparing Main Heatmap...")
  ht1 <- Heatmap(
    
    #Main Stuff
    matrix = mat,
    name = name,
    col = color, 
    
    #Heatmap Legend
    heatmap_legend_param = 
      list(color_bar = "continuous", 
           legend_direction = "horizontal",
           legend_width = unit(5, "cm")
      ), 
    rect_gp = gpar(col = borderColor), 
    
    #Column Options
    show_column_names = labelCols,
    cluster_columns = clusterCols, 
    show_column_dend = showColDendrogram,
    clustering_method_columns = "ward.D2",
    column_names_gp = gpar(fontsize = fontsize), 
    column_names_max_height = unit(100, "mm"),
    
    #Row Options
    show_row_names = labelRows,
    row_names_gp = gpar(fontsize = fontsize), 
    cluster_rows = clusterRows, 
    show_row_dend = showRowDendrogram, 
    clustering_method_rows = "ward.D2",
    split = split, 
    
    #Annotation
    top_annotation = ht1Anno, 
    
    #Raster Info
    use_raster = useRaster, 
    raster_device = rasterDevice, 
    raster_quality = rasterQuality
  )
  
  if(!is.null(customRowLabel)){
    if(is.null(customRowLabelIDs)){
      customRowLabelIDs <- rownames(mat)[customRowLabel]
    }
    ht1 <- ht1 + rowAnnotation(link = 
                                 row_anno_link(at = customRowLabel, labels = customRowLabelIDs),
                               width = unit(customLabelWidth, "cm") + max_text_width(customRowLabelIDs))
  }
  
  if(draw){
    draw(ht1, 
         padding = unit(c(padding, padding, padding, padding), "mm"), 
         heatmap_legend_side = "bot", 
         annotation_legend_side = "bot")
  }else{
    ht1
  }
  
}