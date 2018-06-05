###Integrated Assignment, part I
based on the Module 3 Lab Practical by Gavin Douglas and Morgan Langille

In this part of the integrated assignment, we will be analyzing a new 16S sequencing dataset of human stool microbiome using what we learned in Module 3. We will be starting with the same input files - a FASTA sequence files containing the ASVs, and a TSV file containing the abundance data. The analysis will consist of the same steps:

1. Read placement
2. Hidden state prediction
3. Metagenome prediction
4. Pathway inference

The same tools will be used, but the commands to use them will not be provided! One part of the exercise is to use the correct commands and parameters, and the other is to read and understand the main output files. 

### Activating the conda environment

The picrust2 environment can be activated with the following command:
```
source /usr/local/miniconda3/bin/activate picrust2-dev
```

### Exploring input files

Similar to the Module 3 Lab, we have two starting files
* ```16s_abun.tsv```
* ```16s.fna```

These two files can be downloaded using the following command:
```
wget [url]()
```
Note that this will download a compressed file to your current folder, so navigate to your working directory first. The files can be extracted with the following command:

```
tar -xzf input.tar.gz
```

**Question 1: How many ASVs are in this data set?**

## Read placement

First, we will be placing our ASBs within the reference tree using ```place_seqs.py```. The parameters required can be found with:
*```place_seqs.py --help```

Remember what you name your output file, you'll need it soon! Also, you can use up to 4 threads on Amazon Cloud.

**Question 2: What do the numbers in the tree file refer to?**

## Hidden-state prediction

The next step is hidden-state prediction for the abundances of gene families of interest using ```hsp.py```. Refer to the help section! 

Note that we will be running in the maximum parsimony (mp) mode with a fixed seed for both the 16S gene as well as genes in all EC families. The EC predictions will be a bit slow, so it's recommended to do the 16S first. 

**Question 3: For the 16S gene, which ASV has the highest NSTI? What does this mean?**

## Metagenome pipeline
Next, we will be predicting the metagenomes of each sample from the predicted genomes using ```metagenome_pipeline.py```. Both the 16S and EC predictions from the previous step will be needed. Remember to consult the help function! 

The output will be in ```./metagenome_out```. What is in each of the output files? 

**Question 8: Which sample appears to have the highest capacity for the EC family 1.1.1.110?**

The output weighted NSTI values are also useful to explore. You can check out the option section at the bottom of this page if you have time!

The key output files are the stratified and unstratified metagenome predictions. The key difference in the stratified table (```metagenome_out/pred_metagenome_strat.tsv```) is that it contains a column called "sequence", which breaks down the number of genes contributed by individual ASVs. Both of these predicted metagenome files contain the numbers of gene families in each sample. 

Note that these values are derived from the input read depth; therefore, the magnitude of the values will depend on the sequencing depth per sample. Also, note that the sum of gene family abundances per sample (i.e. column sums) will not be equal.

**Question 9: Why would the column sums not be equal even if the input sequence abundance table was rarified so that all samples had the same depth?**

## Pathway inference

The final step in the PICRUSt2 pipeline is to infer pathway abundances based on the presence of gene families. This step is done by wrapping [MinPath](http://omics.informatics.indiana.edu/MinPath/), which determines the minimum number of pathways that can be explained given the presence of gene families.

You can run MinPath over all samples with this command:

```
run_minpath.py -i metagenome_out/pred_metagenome_strat.tsv -m /usr/local/picrust2/MinPath/ec2metacyc_picrust_prokaryotic.txt -p 4 --intermediate minpath_intermediate -o minpath_out
```

The inputs to this tool are:
* ```-i metagenome_out/pred_metagenome_strat.tsv``` - Stratified output of ```metagenome_pipeline.py``` step.
* ```-m MINPATH_MAPFILE``` - path to mapfile of gene families to pathways of interest.
* ```-o OUT_PREFIX``` - Prefix for the two output files.
* ```--intermediate``` - Optional folder where intermediate files will be written..
* ```-p INT``` - Number of processes to run simultaneously.

Once again both stratified and unstratified output files are created: ```minpath_out_strat_path.tsv``` and ```minpath_out_unstrat_path.tsv``` respectively.

The abundance of pathways in these files is based on the mean abundance of the required gene families.

The mapping between pathways and the underlying gene families was given as an input file to the above command (```/usr/local/picrust2/MinPath/ec2metacyc_picrust_prokaryotic.txt```). The intermediate MinPath output files were saved in ```minpath_intermediate```. There is a lot of information in this folder and it wont be used by most users, but it's useful to have these raw files in case you want to more information on how MinPath predicted the presence of a pathway in a sample.

Note that the stratified abundances sum to be equal to the unstratified abundances, which are the overall abundance of that pathway in the sample (**NOTE:** this is a different approach then what is outputted by HUMAnN2 which will be discussed in a future module!).

**Question 10: Given the above, which one of the two following statements is correct?**
  
**1. The stratified pathway abundances represent the abundances expressed by predicted genomes independently**  
**2. The stratified pathway abundances represent the abundances of the community-wide pathway levels contributed by an individual predicted genome.**

## Explore JPLACE file with iTOL (optional)

If there is time remaining you can try reading in the JPLACE file containing placed reads into the interactive Tree of Life website.

First, go to this website: https://itol.embl.de/

Then click on "Upload" at the top of the page.

Choose the JPLACE file output to the intermediate output folder produced at the sequence placement step: ```place_seqs_working/epa_out/epa_result.jplace```. This file contains the possible placement positions for each ASV onto the reference tree along with each placements likelihood.

After a minute or so you should see a circular tree! Any long branches you see are outlier reference 16S sequences that will likely be pruned out in a later release of PICRUSt2.

* Under the "Basic" tab change the "Branch lengths" option to "Ignore". 
* Click on the switch beside "Phylogenetic Placements"

You should now see red dots where the placements are located within the tree. We hope to improve this functionality in the future (e.g. add taxonomic labels on the tips, colour clades, etc.). 

* To search for individual placements, click on the "show query form" button within the "Datasets" tab. A search box opens up on the left which can be used to search by ASV ids. 

**Question 11: Search for the ASV ```d3d5bc15a5f947217d626ad4a99c5757``` - how many possible placements are there for this sequence?**

## Explore weighted NSTI values (optional)

If you still have time you can explore the weighted NSTI values per sample in R. These metrics are useful measures of how close the ASVs in each sample are to reference 16S sequences _on average_.

The weighted NSTIs are output automatically at the ```metagenome_pipeline.py``` step above to this file: ```metagenome_out/weighted_nsti.tsv```.

You can read this file and the metadata for the samples into R with these **commands run in RStudio** (you will need to change the point the path to your working directory, which you can identify by typing ```pwd``` on the command-line):

```{r }
weighted_nsti <- read.table("/path/to/metagenome_out/weighted_nsti.tsv", header=T, sep="\t", row.names=1)
in_meta <- read.table("/path/to/input_files/picrust2_lab_metadata.tsv", header=T, sep="\t")
```

R provides straight-forwards commands for getting basic descriptions of your data. For instance, you can get basic summary statistics with this command:

```{r }
summary(weighted_nsti$weighted_NSTI)
```

This max weighted NSTI value per sample is ~0.05 in this dataset, which is quite low (anything less than 0.06 is considered low).

**Question 12: Why would it be surprising to see high weighted NSTI values in this dataset?**

Let's take a look at the metadata file we read in now. The two key columns are ```biopsy_location``` (either Rectum or Ileum) and ```diagnosis``` (either CD or nonIBD). Note that the biopsies were taken from the same individuals, so the ileum and rectum samples aren't independent of each other. There can be potential biases if more ASVs with higher NSTI values were in samples from one particular biopsy location or with one particular state. It's a good idea to check if the weighted NSTI values differ depending on sample features and conditions of interest. We'll do so by visualizing the weighted NSTI values per sample across both of these key variables. 

To begin we'll need to combine the metadata and weighted NSTI values into the sample dataframe object. These commands will combine the two dataframes and remove unnecessary columns.

```{r }
rownames(in_meta) <- in_meta$External.ID
combined_tab <- in_meta[rownames(weighted_nsti), ]
combined_tab$weighted_NSTI <- weighted_nsti$weighted_NSTI
combined_tab <- combined_tab[, -c(1,2)]
```

To make quick boxplots of how weighted NSTI values differ depending on the conditions described above you can use this command:
```{r }
boxplot(weighted_NSTI ~ ., data=combined_tab, ylim=c(0, 0.055), ylab="Weighted NSTI")
```

Based on these plots it looks like there could be a difference in weighted NSTI values depending on disease state (this isn't significant with the tutorial dataset, but is significant with all samples)! This isn't necessarily surprising since increases in the relative abundance in Proteobacteria and other less common gut bacteria is a key signature of Crohn's disease. Based on this result, these microbes may have slightly higher NSTI values on average, which could result in the PICRUSt2 predictions being slightly less accurate. In this example the difference is quite subtle and is unlikely to have much of an effect, but hopefully this hammers home that this is an important bias to check for in your own data!

