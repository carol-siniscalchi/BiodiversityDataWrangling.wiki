This tutorial will cover all steps from the [master script](https://github.com/carol-siniscalchi/BiodiversityDataWrangling/blob/main/workshop.R).

### Installing and loading packages: 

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