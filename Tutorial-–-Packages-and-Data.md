This tutorial will cover all steps from the [master script](https://github.com/carol-siniscalchi/BiodiversityDataWrangling/blob/main/workshop.R).

## Installing and loading packages: 

We will need to install and load packages. Start a new session in your R environment and proceed. Some of these might be already installed in your computer:

First install:
```
install.packages("caper")
install.packages("geiger")
install.packages("stringr")
install.packages("phytools")
install.packages("ggplot2")
install.packages("dplyr")
```

Then load:
```
library(caper)
library(geiger)
library(stringr)
library(phytools)
library(ggplot2)
library(dplyr)
```

Now set up a working directory. This is the directory where all inputs will be sourced from and where outputs will be saved. Make sure the path points out to the folder containing the dowloaded files:

```
setwd("~/Desktop/workshop/")
getwd()
```

## Preparing our datasets

### Fetching the tree

Now we will read the tree file into R so we can use it in our analyses. The tree provided is dated (the values in the nodes represent ages) and rooted. 
```
tree = read.tree("workshop.tree.tre")
```

We can be extra careful and check if the tree is binary (no polytomies) and ultrametric. These commands will also force the tree to be binary, if polytomies are present, and force it to be ultrametric by making small adjustments on branch lengths.  
```
if(is.binary(tree)) {
	print("TRUE")
	} else {
	tree <- multi2di(tree)
	}

if(is.ultrametric(tree)) {
  print("TRUE")
} else {
  tree <- force.ultrametric(tree, method="extend")
}
````
One of the most common problems that we face when combining datasets from different origins is mismatched names. This is a problem because most methods will look at the names on your tree and/or dataset to combine layers of data, so we need to make sure we keep the names consistent throughout. We can use the `head` function to check the format of the tree tip labels:
```
head(tree$tip.label)
```
The result should look more or less like this:
```
[1] "Cercidoideae_Cercis_species1_FMN_P063_WH12"        "Detarioideae_Copaifera_species1_FMN_P090_WC08"    
[3] "Caesalpinioideae_Ceratonia_species1_FMN_P074_WD12" "Mimosoid_Tetrapterocarpon_species2_FMN_P092_WD03" 
[5] "Mimosoid_Tetrapterocarpon_species1_FMN_P092_WD02"  "Caesalpinioideae_Gleditsia_species1_FMN_P113_WD01"
```
In large projects, many times samples are assigned codes that are used across sub-projects or by different working groups. This type of system can be very useful for management, but is inconvenient when we need only species names. Let's clean up the tip labels to keep only the species name on them. We will use the `gsub` command to replace specific parts of the tip labels with nothing:
```
tree$tip.label <- gsub("_FMN.*", "", tree$tip.label)
tree$tip.label <- gsub("Mimosoid_", "", tree$tip.label)
tree$tip.label <- gsub("Cercidoideae_", "", tree$tip.label)
tree$tip.label <- gsub("Detarioideae_", "", tree$tip.label)
tree$tip.label <- gsub("Caesalpinioideae_", "", tree$tip.label)
tree$tip.label <- gsub("_KIB.*", "", tree$tip.label)
``` 
Use the `head` command again to check if the labels are clean.

If you want to save a new tree file with the clean labels, you can use the `write.tree` function:
```
write.tree(tree, file = "new.workshop.tre")
```
### Calculating diversification rates

One of the main goals of Macroevolution is to investigate the abiotic and biotic factors that influence speciation and extinction rates in different lineages. Here we will calculate the "tip diversification rates" of the terminals included in our tree. The function bellow was initially proposed by Jetz et al. (2012). We first need to load this custom function into our environment so we can use it in our tree:
```
DR_statistic <- function(tree, return.mean = FALSE){
  rootnode <- length(tree$tip.label) + 1
  sprates <- numeric(length(tree$tip.label))
  for (i in 1:length(sprates)){
    print(i)
    node <- i
    index <- 1
    qx <- 0
    while (node != rootnode){
      el <- tree$edge.length[tree$edge[,2] == node]
      node <- tree$edge[,1][tree$edge[,2] == node]			
      qx <- qx + el* (1 / 2^(index-1))			
      index <- index + 1
    }
    sprates[i] <- 1/qx
  }
  if (return.mean) {
    return(mean(sprates))		
  } else {
    names(sprates) <- tree$tip.label
    return(sprates)
  }
}
```

Now we can use to calculate the rates:
```
DR <- DR_statistic(tree)
```

We can save this DR object as a csv for future use:
```
write.csv(paste0(names(DR), ",", DR, sep=""), "tip_DR_mimosoid.csv", row.names = FALSE, quote=FALSE)
```

And we can plot the DR values over the tree as a continuous trait so we can observe its distribution across lineages. This is not a character reconstruction, it's just a mapping function:
```
obj = contMap(tree,DR,plot=FALSE)
pdf(file="mimosoid.DR.pdf", width = 70, height = 200)
plot((setMap(obj,invert=TRUE)),legend=0.7*max(nodeHeights(tree)),sig=2,fsize=c(0.7,0.9),leg.txt="DR")
dev.off()
```

### Fetching environmental datasets

There are many sources of freely available environmental data: [WorldClim](https://www.worldclim.org/data/bioclim.html) is one of the more widely used, but there are also sources available for [elevation](https://www.usgs.gov/centers/eros/science/usgs-eros-archive-digital-elevation-global-30-arc-second-elevation-gtopo30), [soil characteristics](https://www.isric.org/explore/soilgrids) and land cover. Here we will use annual mean temperature (BioClim1) and elevation as examples. The csv files provided contain the mean value of each variable for each taxon, calculated across the whole distribution range of each taxon. There are many ways to extract values from GeoTIFF files, like the R package [raster](https://cran.r-project.org/web/packages/raster/index.html).

We'll repeat the following steps for all layers:
Read the csv file:
```
BIO1 <- read.csv("BIOCLIM_1.average.csv", header = FALSE, stringsAsFactors = FALSE, row.names = NULL, sep = ",")
```
Attribute names to the columns:
```
colnames(BIO1) <- c("species", "BIO1")
```
And use the following function to keep only unique rows:
```
BIO1 <- distinct(BIO1, species, .keep_all= TRUE)
```

Next variable:
```
elevation <- read.csv("GTOPO30_ELEVATION.average.csv", header = FALSE, stringsAsFactors = FALSE, row.names = NULL, sep = ",")
colnames(elevation) <- c("species", "elevation")
elevation <- distinct(elevation, species, .keep_all= TRUE)
```

And we'll also input the DR values using the same commands:
```
DR <- read.csv("tip_DR_mimosoid.csv", header = FALSE, stringsAsFactors = FALSE, row.names = NULL, sep = ",")
colnames(DR) <- c("species", "DR")
DR <- distinct(DR, species, .keep_all= TRUE)
```

Now we'll combine these three variables into a data frame, using the `merge` function and combining the values using the `species` column:
```
combined = merge(BIO1, elevation, by = "species")
combined = merge(combined, DR, by = "species")
```

Check type of object:
```
is.data.frame(combined)
```

The data frame should look like this:
```
   species          BIO1     elevation  DR
1  Abarema_species1 195.000  176.6000 0.13426469
2 Abarema_species10 190.000 1251.0000 0.06371259
3 Abarema_species11 249.043   90.2609 0.13311104
4 Abarema_species12 262.448   82.0729 0.07255976
5 Abarema_species13 209.900  577.7250 0.04262101
6 Abarema_species14 208.333  411.8330 0.12679194
```
This dataframe can be further expanded by adding more columns for other variables, as long as the species names are matched in all sources.  You would need to load each layer separately and combined them with the `merge` function. 

### Fetch trait dataset (nodulation state)

Nodulation is a complicated trait to study: nodules are located in roots and therefore hard to collect, they can be easily confused with other things, like parasites and they are not always present in the roots, even if the plant has the ability to do it. The most up-to-date data we have now is described at genus level, and usually extrapolated to species. Our original nodulation database is scored by genus, and we will have to adapt it to get a state for each tip of the phylogeny. 

First, let's load the data:
```
nodulation <- read.csv("mimosoid.nod.status.csv")
```

Use the `head` command to check the format of this database:
```
           Genus Nodulating
1        Abarema        Yes
2         Acacia        Yes
3      Acaciella        Yes
4    Adenanthera    Unknown
5     Adenopodia        Yes
6 Afrocalliandra    Unknown
```

Now we will do several operations to expand the classification to all species of the genera listed in the nodulation file. 
First we will create a new column on our dataframe with genus names:
```
combined$genus <- combined$species
combined$genus <- str_replace(combined$genus, "_.*", "")
```

Then we will place all the genus names and nodulation status in a list:
```
change_list <- setNames(as.character(nodulation$Nodulating), as.character(nodulation$Genus))
```

Now we apply the generic nodulation status to all species, based on the new "Genus" column:
``` 
combined$nodulation <- lapply(combined$genus, function(x) if(any(!is.na(x))) change_list[x] else NA)
```

Now we will remove rows that have unknown or NA values:
```
combined.fixed <- na.omit(combined)
combined.fixed <- combined.fixed[!(combined.fixed$nodulation == "Unknown"),]
combined.fixed <- combined.fixed[!(combined.fixed$nodulation == "variable"),]
combined.fixed <- combined.fixed[!(combined.fixed$nodulation == "NULL"),]
combined.fixed <- combined.fixed[!is.null(combined.fixed$nodulation),]
```
If you are keeping track of the number of observations in each object, you'll notice a drop in the number of observations here. 

Then we make sure our object has the right format:
```
combined.fixed <- as.data.frame(lapply(combined.fixed, unlist))
combined.fixed$nodulation <- as.factor(combined.fixed$nodulation)
```
We then give the row names the same names as the species:
```
rownames(combined.fixed) <- combined.fixed$species
```

Then we remove the "genus" column:
```
combined.fixed$genus <- NULL
names(combined.fixed)[names(combined.fixed) == 'x'] <- 'combined'
row.names(combined.fixed) <- combined.fixed$species
```

Now we will use a function of the `caper` package to make sure all our tree tips match with environmental values:
```
treedata_object = treedata(tree, combined.fixed)
```

Let's create a new tree object and dataframe with the trimmed observations, and make sure everything is in the right format:
```
tree.reduced <- treedata_object$phy
data.reduced <- treedata_object$data
data.reduced <- data.frame(matrix(unlist(data.reduced), nrow=nrow(data.reduced)), stringsAsFactors=FALSE)
colnames(data.reduced) = c(colnames(combined.fixed))
data.reduced$nodulation <- as.factor(data.reduced$nodulation)
```
If we use `head` to look at our new `data.reduced` object, that's what we see now:
```
	    species     BIO1  elevation         DR nodulation
1  Abarema_species1 195.0000  176.60000 0.13426469        Yes
2 Abarema_species10 190.0000 1251.00000 0.06371259        Yes
3 Abarema_species11 249.0430   90.26090 0.13311104        Yes
4 Abarema_species12 262.4480   82.07290 0.07255976        Yes
5 Abarema_species13 209.9000  577.72500 0.04262101        Yes
6 Abarema_species14 208.3330  411.83300 0.12679194        Yes
```
