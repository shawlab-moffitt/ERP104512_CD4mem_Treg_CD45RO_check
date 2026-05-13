



library(data.table)
library(dplyr)
library(recount)
library(recount3)
library(IRanges)
library(GenomicRanges)
library(rtracklayer)
library(GenomicFeatures)


proj_name <- "AML_CD45RO"
proj <- "ERP104512"
#jxncoord <- "chr22:28796127-28796153"
jxncoord <- "chr1:198692372-198703297" # there is a repeat
gene <- "PTPRC"
buffer <- 3
verbose <- TRUE
#gtf_ref_file <- "M:\\dept\\Dept_BBSR\\Projects\\Shaw_Timothy\\3352_Splicing_Pipeline_2021\\references\\hg38_release35_GRCh38.p13\\GTF\\gencode.v35.primary_assembly.annotation.gtf"
gtf_ref_file <- "/Users/4472414/Documents/Current_Manuscripts/JunctionScope/gencode.v35.primary_assembly.annotation.gtf"
#"/Volumes/Shaw_Timothy/3352_Splicing_Pipeline_2021/references/hg38_release35_GRCh38.p13/GTF/gencode.v35.primary_assembly.annotation.gtf"
out_dir <- "/Users/4472414/Documents/Current_Manuscripts/JunctionScope/Recount_CD45RO_Test_CD4Tcells_ERP104512_20260513/"


# Setup output dir
if (!dir.exists(out_dir)) {
  dir.create(out_dir,showWarnings = FALSE,recursive = TRUE)
}

target_junction_coord <- jxncoord

# Setup recount3 cache
recount3_cache_rm()
dir.create(paste0(out_dir,"/recount3_",proj,"_temp_cache"), showWarnings = FALSE, recursive = TRUE)
recount3_cache(paste0(out_dir,"/recount3_",proj,"_temp_cache"))

# Load in data of Recount3 available projects
options("recount3_organism_mouse_project_homes_URL_http://duffel.rail.bio/recount3" = c("data_sources/sra"))
options("recount3_organism_human_project_homes_URL_http://duffel.rail.bio/recount3" = c("data_sources/sra", "data_sources/gtex", "data_sources/tcga"))
recount3_Projects_h <- available_projects("human")
recount3_Projects_m <- available_projects("mouse")
projects_avail <- rbind(recount3_Projects_h,recount3_Projects_m)
rm(recount3_Projects_h,recount3_Projects_m)

# Check that user provided project name is available project in Recount3
if (!proj %in% projects_avail$project) {
  stop("Project name provided not found in Recount3 project list")
}

# Extract Recount3 project information to load in data
Proj_home <- projects_avail[which(projects_avail$project == proj),"project_home"][1]
Proj_org <- projects_avail[which(projects_avail$project == proj),"organism"][1]
Proj_source <- projects_avail[which(projects_avail$project == proj),"file_source"][1]
rm(projects_avail)
#which(projects_avail$project == "ERP104512")


# Load in project data from Recount3
proj_jxn <- recount3::create_rse_manual(
  project = proj,
  project_home = "data_sources/sra",
  organism = "human",
  type = "jxn",
  verbose = verbose
)

# Extract junction name information
proj_jxn_rowData <- rowRanges(proj_jxn)
# Extract meta data
proj_jxn_meta <- as.data.frame(colData(proj_jxn))

# Load in GTF by given gene of interest
gtf_gene <- fread(cmd = paste("grep", shQuote(paste0("\"",gene,"\";")), shQuote(gtf_ref_file)), data.table = F)

# Extract gene position information
gtf_gene_chr <- gtf_gene[1,1]
gtf_gene_str <- min(gtf_gene[,4],na.rm = T)
gtf_gene_end <- max(gtf_gene[,5],na.rm = T)
gtf_gene_std <- max(gtf_gene[,7],na.rm = T)

# Assign gene of interest position variable for output
target_gene_coord <- paste0(gtf_gene_chr,":",gtf_gene_str,"-",gtf_gene_end)

# Extract total splice junction count per sample
total_sample_jxn_count <- proj_jxn_meta[,c("external_id","recount_qc.star.number_of_splices._total")]
colnames(total_sample_jxn_count)[2] <- "total_sample_jxn_count"

# extract gene region from granges object
## Make granges object of gene region
gene_GRanges <- GenomicRanges::GRanges(gtf_gene_chr, IRanges(gtf_gene_str, gtf_gene_end, names = gene), gtf_gene_std)
## Overlap coordinates between gene GRanges and proj_jxn rows
gene_jxn_rowData <- IRanges::subsetByOverlaps(proj_jxn_rowData,gene_GRanges)
### subset out known/canonical junction
gene_jxn_rowData_knownJ <- gene_jxn_rowData[which(gene_jxn_rowData$annotated == 1)]



# Extract gene region jxn assay data
## Extract proj_jxn assay
proj_jxn_assay <- assay(proj_jxn)
## Subset assay based on gene of interest jxn coordinates
gene_jxn_assay <- proj_jxn_assay[names(gene_jxn_rowData),]
gene_jxn_assay_knownJ <- gene_jxn_assay[names(gene_jxn_rowData_knownJ),]



# junction of interest position
targetJxn_split <- strsplit(target_junction_coord,":")[[1]]
targetJxn_chr <- targetJxn_split[1]
targetJxn_str <- as.numeric(strsplit(targetJxn_split[2],"-")[[1]][1])
targetJxn_end <- as.numeric(strsplit(targetJxn_split[2],"-")[[1]][2])

# Extract junction coordinates from gene GRanges object
## Make GRanges object of junction coordinates with +/- buffer range
jxn_GRanges <- GenomicRanges::GRanges(targetJxn_chr, IRanges(targetJxn_str, targetJxn_end, names = gene), gtf_gene_std)
## Overlap junction coordinates that lie between the junction coordinates +/- buffer
jxn_rowData <- IRanges::subsetByOverlaps(gene_jxn_rowData,jxn_GRanges,type = "equal", maxgap = buffer)

## Junction name from recount
recount3_junction_coord <- names(jxn_rowData)[1]

# Calculate junction counts
geneJxn_data <- sapply(colnames(gene_jxn_assay),function(sample) {
  # Target junction count
  if (recount3_junction_coord %in% rownames(gene_jxn_assay)) {
    sample_targetJxn_count <- gene_jxn_assay[recount3_junction_coord,sample]
  } else {sample_targetJxn_count<-NA}
  # Gene level junction counts - of known/canonical junctions
  sample_geneJxn_mean <- mean(gene_jxn_assay_knownJ[,sample], na.rm = T)
  sample_geneJxn_median <- median(gene_jxn_assay_knownJ[,sample], na.rm = T)
  sample_geneJxn_sum <- sum(gene_jxn_assay_knownJ[,sample], na.rm = T)
  sample_geneJxn_coll <- paste0(gene_jxn_assay_knownJ[,sample], collapse = ", ")
  return(c(targetJxn_recount3_count = sample_targetJxn_count,
           geneJxn_count_mean = sample_geneJxn_mean,
           geneJxn_count_median = sample_geneJxn_median,
           sample_geneJxn_sum = sample_geneJxn_sum,
           geneJxn_counts = sample_geneJxn_coll))
},USE.NAMES = T,simplify = F)
geneJxn_data_df <- as.data.frame(do.call(rbind, geneJxn_data))
geneJxn_data_df[,1:4] <- apply(geneJxn_data_df[,1:4],2,as.numeric)
geneJxn_data_df <- cbind(external_id = rownames(geneJxn_data_df),geneJxn_data_df)


proj_jxn_data <- merge(geneJxn_data_df,total_sample_jxn_count,all = T)

proj_jxn_data <- cbind(proj_jxn_data[,1,drop = F],
                       gene = gene,
                       target_junction_coord = target_junction_coord,
                       recount3_junction_coord = recount3_junction_coord,
                       target_gene_coord = target_gene_coord,
                       proj_jxn_data[,-1])

proj_jxn_data2 <- merge(proj_jxn_meta[,c("external_id","sra.sample_name")],proj_jxn_data,all = T)

tjxn_cpm <- (proj_jxn_data2[,"targetJxn_recount3_count"]/proj_jxn_data2$total_sample_jxn_count)*1000000
tjxn_r2gmed <- proj_jxn_data2[,"targetJxn_recount3_count"]/proj_jxn_data2$geneJxn_count_median
tjxn_r2gmean <- proj_jxn_data2[,"targetJxn_recount3_count"]/proj_jxn_data2$geneJxn_count_mean
tjxn_r2gs_p1k <- (proj_jxn_data2[,"targetJxn_recount3_count"]/proj_jxn_data2$sample_geneJxn_sum)*1000

add_df <- data.frame(tjxn_cpm,tjxn_r2gmed,tjxn_r2gmean,tjxn_r2gs_p1k)
colnames(add_df)[1] <- paste0(gene,"_Jxn_CountsPerMillion")
colnames(add_df)[2] <- paste0("Prop_",gene,"_TargetJxn_Rel2GeneMedian")
colnames(add_df)[3] <- paste0("Prop_",gene,"_TargetJxn_Rel2GeneMean")
colnames(add_df)[4] <- paste0(gene,"_TargetJxn_Rel2GeneSum_per1kReads")

proj_jxn_data3 <- cbind(proj_jxn_data2,add_df)
proj_jxn_data4 <- proj_jxn_data3 %>%
  relocate(any_of(colnames(add_df)), .after = targetJxn_recount3_count) %>%
  as.data.frame()

write.table(proj_jxn_data4,paste0(out_dir,"/",proj_name,"_junctionScopeR_output.txt"), sep = '\t', row.names = F)

proj_meta = proj_jxn_meta

# extract sample attributes from recount provided meta data
proj_meta_slim <- proj_meta[,c("external_id","sra.sample_attributes")]
proj_meta_slim_attr <- sapply(proj_meta_slim$external_id,function(sample) {
  attr <- proj_meta_slim[which(proj_meta_slim$external_id == sample),2]
  attr_list <- strsplit(attr,"\\|")[[1]]
  attr_list_splt <- strsplit(attr_list,";;")
  attr_list_splt2 <- sapply(attr_list_splt,function(x) {
    x_out <- x[2]
    names(x_out) <- x[1]
    return(x_out)
  })
  return(attr_list_splt2)
}, USE.NAMES = T, simplify = F)
proj_meta_slim_attr_df <- as.data.frame(do.call(rbind,proj_meta_slim_attr))
proj_meta_slim_attr_df <- cbind(external_id = rownames(proj_meta_slim_attr_df),
                                proj_meta_slim_attr_df)


write.table(proj_meta_slim_attr_df,paste0(out_dir,"/",proj_name,"_MetaData_output.txt"), sep = '\t', row.names = F)






