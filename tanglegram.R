#!/usr/bin/env Rscript

library(phytools)
library(ggtree)
library(optparse)

# Define command line options
option_list <- list(
  make_option(c("-a", "--tree1"), type="character", 
              help="Path to first Newick tree file", metavar="character"),
  make_option(c("-b", "--tree2"), type="character", 
              help="Path to second Newick tree file", metavar="character"),
  make_option(c("-o", "--output"), type="character", 
              help="Output file name (determines format based on extension)", metavar="character"),
  make_option(c("-g", "--outgroup"), type="character", default=NULL,
              help="Outgroup species name for rooting both trees", metavar="character"),
  make_option(c("-t", "--tip_size"), type="double", default=2.2,
              help="Tip label text size [default: %default]", metavar="double"),
  make_option(c("-n", "--node_size"), type="double", default=1.5,
              help="Internal node label text size [default: %default]", metavar="double"),
  make_option(c("-s", "--show_nodes"), type="logical", default=TRUE,
              help="Show internal node labels [default: %default]", metavar="logical"),
  make_option(c("-w", "--branch_width"), type="double", default=1,
              help="Branch line thickness [default: %default]", metavar="double"),
  make_option(c("-l", "--link_width"), type="double", default=2,
              help="Tangle line thickness [default: %default]", metavar="double"),
  make_option(c("-c", "--link_color"), type="character", default="red",
              help="Tangle line color [default: %default]", metavar="character"),
  make_option(c("-p", "--link_transparency"), type="double", default=0.6,
              help="Tangle line transparency (0-1) [default: %default]", metavar="double"),
  make_option(c("-x", "--tree_width"), type="integer", default=2000,
              help="Width of each tree in pixels [default: %default]", metavar="integer"),
  make_option(c("-z", "--tangle_width"), type="integer", default=2000,
              help="Width of tangle zone in pixels [default: %default]", metavar="integer"),
  make_option(c("-y", "--height"), type="integer", default=8000,
              help="Height of image in pixels [default: %default]", metavar="integer"),
  make_option(c("-1", "--title1"), type="character", default=NULL,
              help="Title for first tree (defaults to filename)", metavar="character"),
  make_option(c("-2", "--title2"), type="character", default=NULL,
              help="Title for second tree (defaults to filename)", metavar="character"),
  make_option(c("-r", "--title_size"), type="double", default=3,
              help="Title text size [default: %default]", metavar="double")
)

# Parse command line arguments
opt_parser <- OptionParser(option_list=option_list)
opt <- parse_args(opt_parser)

# Check required arguments
if (is.null(opt$tree1) | is.null(opt$tree2) | is.null(opt$output)) {
  print_help(opt_parser)
  stop("Tree files and output file are required")
}

# Set default titles to filenames if not provided
title1 <- ifelse(is.null(opt$title1), basename(opt$tree1), opt$title1)
title2 <- ifelse(is.null(opt$title2), basename(opt$tree2), opt$title2)

# Load trees
tree1 <- ape::read.tree(file=opt$tree1)
tree2 <- ape::read.tree(file=opt$tree2)

# Root trees if outgroup provided
if (!is.null(opt$outgroup)) {
  # Find and root first tree
  rootnum1 <- which(tree1$tip.label == opt$outgroup)
  if (length(rootnum1) == 0) {
    stop(paste("Outgroup", opt$outgroup, "not found in tree1"))
  }
  tree1 <- reroot(tree1, rootnum1, position=0.5*tree1$edge.length[which(tree1$edge[,2]==rootnum1)])
  tree1 <- rootedge.to.singleton(tree1)
  
  # Find and root second tree
  rootnum2 <- which(tree2$tip.label == opt$outgroup)
  if (length(rootnum2) == 0) {
    stop(paste("Outgroup", opt$outgroup, "not found in tree2"))
  }
  tree2 <- reroot(tree2, rootnum2, position=0.5*tree2$edge.length[which(tree2$edge[,2]==rootnum2)])
  tree2 <- rootedge.to.singleton(tree2)
}

# Ladderize trees
tree1 <- ladderize(tree1)
tree2 <- ladderize(tree2)

# Remove 'Root' labels from node labels if they exist
if (!is.null(tree1$node.label)) {
  # Remove 'Root' labels (case insensitive)
  tree1$node.label[which(tolower(tree1$node.label) == "root")] <- ""
}

if (!is.null(tree2$node.label)) {
  # Remove 'Root' labels (case insensitive)
  tree2$node.label[which(tolower(tree2$node.label) == "root")] <- ""
}

# Create tanglegram with rotation to minimize crossings
hp.cophylo <- cophylo(tree1, tree2, rotate=TRUE)

# Determine output format from file extension
output_format <- tools::file_ext(opt$output)
if (!(output_format %in% c("pdf", "png"))) {
  stop("Output file must have .pdf or .png extension")
}

# Calculate total width
total_width <- opt$tree_width * 2 + opt$tangle_width

# Add extra space for titles (10% of height)
extra_height <- opt$height * 0.1
total_height <- opt$height + extra_height

# Create plot with specified dimensions and extra height for titles
if (output_format == "pdf") {
  # Convert pixels to inches (assuming 300 DPI)
  width_inches <- total_width / 300
  height_inches <- total_height / 300
  pdf(file=opt$output, width=width_inches, height=height_inches)
} else {
  png(file=opt$output, width=total_width, height=total_height)
}

# Adjust margins to accommodate titles
par(oma=c(5.1, 4.1, 8.1, 2.1))  # Increase top margin

# Plot tanglegram with customizable parameters
plot(hp.cophylo, 
     link.type="curved",
     link.lwd=opt$link_width,
     link.lty="solid",
     link.col=make.transparent(opt$link_color, opt$link_transparency),
     fsize=opt$tip_size,
     lwd=opt$branch_width)

# Add node labels if requested - with proper checking
if (opt$show_nodes) {
  # Check if tree1 has node labels and they're not all empty
  if (!is.null(hp.cophylo$trees[[1]]$node.label) && 
      length(hp.cophylo$trees[[1]]$node.label) > 1 && 
      any(nzchar(hp.cophylo$trees[[1]]$node.label[2:length(hp.cophylo$trees[[1]]$node.label)]))) {
    
    # Filter out empty labels and get corresponding edges
    node_labels1 <- hp.cophylo$trees[[1]]$node.label[2:hp.cophylo$trees[[1]]$Nnode]
    non_empty_indices1 <- which(nzchar(node_labels1))
    
    if (length(non_empty_indices1) > 0) {
      edgelabels.cophylo(
        node_labels1[non_empty_indices1],
        edge=sapply((2:hp.cophylo$trees[[1]]$Nnode)[non_empty_indices1] + Ntip(hp.cophylo$trees[[1]]),
                    function(n,e) which(e==n), e=hp.cophylo$trees[[1]]$edge[,2]),
        frame="none", cex=opt$node_size, adj=c(0.5, -0.5))
    }
  }
  
  # Check if tree2 has node labels and they're not all empty
  if (!is.null(hp.cophylo$trees[[2]]$node.label) && 
      length(hp.cophylo$trees[[2]]$node.label) > 1 && 
      any(nzchar(hp.cophylo$trees[[2]]$node.label[2:length(hp.cophylo$trees[[2]]$node.label)]))) {
    
    # Filter out empty labels and get corresponding edges
    node_labels2 <- hp.cophylo$trees[[2]]$node.label[2:hp.cophylo$trees[[2]]$Nnode]
    non_empty_indices2 <- which(nzchar(node_labels2))
    
    if (length(non_empty_indices2) > 0) {
      edgelabels.cophylo(
        node_labels2[non_empty_indices2],
        edge=sapply((2:hp.cophylo$trees[[2]]$Nnode)[non_empty_indices2] + Ntip(hp.cophylo$trees[[2]]),
                    function(n,e) which(e==n), e=hp.cophylo$trees[[2]]$edge[,2]),
        frame="none", which="right", cex=opt$node_size, adj=c(0.5, -0.5))
    }
  }
}

# Add titles using mtext with increased line spacing to position them above the plot
mtext(title1, side=3, line=1, adj=0.25, cex=opt$title_size, font=2, outer=TRUE)
mtext(title2, side=3, line=1, adj=0.75, cex=opt$title_size, font=2, outer=TRUE)

dev.off()

cat("Tanglegram saved to", opt$output, "\n")
cat("Image dimensions:", total_width, "x", total_height, "pixels (including title space)\n")
cat("Tree 1 title:", title1, "\n")
cat("Tree 2 title:", title2, "\n")