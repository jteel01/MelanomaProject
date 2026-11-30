# Analysis of Melanoma Cell Lines

## About this project
This is a Python script used to analyze RNA-Seq gene count data produced from the nf-core/rnaseq pipeline.
This script outputs include a PCA, a heatmap of the top 50 most variable genes, 
and a bar graph of the raw counts.

## Input
- File --> tsv file from the RNA-Seq pipeline output located in the star_salmon folder
  - e.g. `salmon.merged.gene_counts.tsv` (the default name from the nf-core/rnaseq pipeline)
  - first 2 standard columns: 
    - `gene_id` --> the rows should contain the unique ID's from the Ensembl database
    - `gene_name` --> the rows should contain the name of the specific gene  
  - the remaining columns headers should be the specific samples that you selected
    - the columns should be named 'group_replicate' (must contain '_')
    - each of the rows will contain the raw read count value for the specific gene in that row

## Requirements 
- Python 3.9.6
- Packages: 
  - pandas (`import pandas as pd`)
  - numpy (`import numpy as np`)
  - seaborn (`import seaborn as sns`)
  - matplotlib (`from pylab import *`)
  - scikit-learn (`from sklearn.decomposition import PCA`)
- Copy and paste the below into your terminal to install the necessary packages: 
```
pip install pandas numpy matplotlib seaborn scikit-learn
```

## How to run this code 
1) Download this repository as a zip file to your computer to obtain the code. Unzip the file.
2) Locate the file - it should appear in the downloads folder on your computer.
3) Open the unzipped folder in PyCharm or use your computer's terminal to open the folder using `cd`.
4) Run the script 
   - Terminal: go into the project folder using `cd` then the `path to the unzipped folder`->
   run the script using `python3` then add the `script_name.py` and the gene raw count file `gene_counts.tsv`
   - PyCharm: select current file -> edit configurations -> add new run configuration ->
   search for `Python` -> under the `Run` portion -> select your appropriate project
   -> select the appropriate script you would like to run -> 
   then copy and paste the path of the tsv file into the `script parameters` region -> 
   then select `OK` at the bottom of the screen -> press the play button at the top of the screen to run the script  
5) The graphs are then saved to the project folder 


## What the script does
1) Import all necessary modules

2) Convert the tsv file into a readable data table

3) Remove the first 2 columns of the data table to make the data more accessible for creation of graphs 
and to allow only numbers to remain for calculations

4) Calculate the log of the values in the table and swaps the data's rows and columns. 
   - This step prevents any values whose gene reads = 0 from causing errors and
   also compresses the range of counts to avoid large counts from skewing the analysis. 

5) Create a PCA
   - The code determines the 2 principal components and calculates the % of variation between each
   - Assigns the groups based upon their name by removing the information after the '_'
   - Creates a scatterplot of the PC1 vs PC2 scores, where each dot is a sample, colored by the different groups, and the % is shown on each axis
6) Create a heatmap of the top 50 most variable genes in your log2- transformed counts
   - Re-utilizes the data frame containing the `gene_name` column
   - Separates the top 50 genes that contain the most variation in expression in the data 
   - Creates a heatmap based on indicated colors, axis labels, and chosen log2- transformed counts
7) Create a bar graph
   - Enter your gene of choice into the `.loc[...]` line
   - The bars will display the raw gene counts for your gene of choice on the Y-axis 
   - X-axis groups come from the labels used earlier/columns samples names without '_'
   - The graph will create error bars which are representative of the variation of the replicates 

## Output
The output will be 3 separate `.png` files: 1 PCA image, 1 heatmap image, and 1 bar graph. 
The images will be saved to the same folder where the script is located. The terminal will print
the output of what each of the new data frames. During the run a "plots" window will pop up displaying 
a preview of the graphs. 

## Data Source 
This project used the following data:
  - Dataset: GEO accession GSE284779 (raw reads downloaded from SRA)
    https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284779
  - Samples: 

| Sample Name | SRR Accession | Cell Line | Group |
|-------------|---------------|-----------|-------|
| normal_25   | SRR19328825   |    NHEM   |Normal |
| normal_24   | SRR19328824   |    NHEM   |Normal |
| sbcl2_18    | SRR19328818   |   Sbcl-2  |Primary melanoma |
| sbcl2_19    | SRR19328819   |   Sbcl-2  |Primary melanoma |
| wm3211_16   | SRR19328816   |   WM3211  |Metastatic melanoma |
| wm3211_17   | SRR19328817   |   WM3211  |Metastatic melanoma |

  - Original Study: Kappelmann-Fenzl M, Gebhard C, Matthies AO, Kuphal S, Rehli M, Bosserhoff AK. C-Jun drives melanoma progression in PTEN wild type melanoma cells. Cell Death Dis. 2019 Aug 5;10(8):584. doi: 10.1038/s41419-019-1821-9. PMID: 31378787; PMCID: PMC6680049.
    https://pmc.ncbi.nlm.nih.gov/articles/PMC6680049/
  - How my counts were made: 
    - nf-core/rnaseq v3.28.0
    - Nextflow 26.10.6 
    - SingularityPRO 4.1.2
    - Slurm on SDSC Expanse
    - Human genome GRCh38 (Ensembl 116)
    - SRA Toolkit 2.10.9 (prefetch, fasterq-dump)
