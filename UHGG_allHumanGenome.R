# Download all human Genome ----------------------------------------------------------------
if(F){
devtools::document("./smFGSS") 
devtools::load_all("./smFGSS") 
site = 'https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/'  
genomes = read_tsv('./genomes-all_metadata.tsv')
genomes <- genomes[c('Species_rep','Lineage')]
genomes$species <- stringr::str_split(genomes$Lineage,';', simplify = TRUE)[,7]
genomes$species <- stringr::str_split(genomes$species,'s__', simplify = TRUE)[,2]
genomes = genomes%>% unique() 
}
download_gene_annotations(site =site,species = unique(genomes$species)) 
geneSet= build_functional_geneset_dictionary(species = unique(genomes$species), min_genes = 3)  

# FGS-gene mapping -------------------------------------------
ids = gsub('\\.gff','',dir('./gtf/'))
geneSet= build_functional_geneset_dictionary(mgyg_ids = unique(ids), min_genes = 1)  
freq = lapply(geneSet, function(x){
  fin = lapply(names(x),function(y){
    df = x[y][[1]]
    foo = df[,1]  %>% table() %>% data.frame()
    foo$DB = y
    return(foo)
    }) %>% list.rbind() %>% data.frame()
  return(fin)
})
freqTermsNumber = lapply(geneSet, function(x){
  fin = lapply(names(x), function(y){
    df = x[y][[1]]
    if(is.null(df) || nrow(df) == 0 || length(df[,1]) == 0) {
      return(data.frame(Freq = numeric(), DB = character()))
    }
    foo = df[,2] %>% table() %>% data.frame()
    if(nrow(foo) == 0) {
      return(data.frame(Freq = numeric(), DB = character()))
    }
    foo$DB = y
    return(foo)
  }) 
  fin = dplyr::bind_rows(fin)
  return(fin)
}) 
freqTermsNumber = lapply(freqTermsNumber, function(df){
  names(df)[1] = 'terms'
  df = df[df$Freq>=3,]
  return(df)
})
####
#Fig2A  FGS Counts
####
if(F){
  freqDB = lapply(names(freqTermsNumber), function(x){
    df = freqTermsNumber[x][[1]]
    fin = table(df$DB)
    fin$species = x
    return(fin)
  }) %>% list.rbind() %>% data.frame()
  freqDB = apply(freqDB, 2,function(x){
    unlist(x)
  }) 
  freqDB = data.frame(freqDB) 
  freqDB$COG_terms = as.numeric(freqDB$COG_terms)
  freqDB$EC = as.numeric(freqDB$EC)
  freqDB$GOs = as.numeric(freqDB$GOs)
  freqDB$KEGG_Module = as.numeric(freqDB$KEGG_Module)
  freqDB$KEGG_Pathway = as.numeric(freqDB$KEGG_Pathway)
  freqDB$KEGG_rclass = as.numeric(freqDB$KEGG_rclass)
  freqDB$KEGG_Reaction = as.numeric(freqDB$KEGG_Reaction)
  freqDB = freqDB %>% na.omit()
  freqDB %>% head
  long_data <- melt(freqDB, 
                    id.vars = "species", 
                    variable.name = "database", 
                    value.name = "count")  
  summary_stats <- long_data %>%
    group_by(database) %>%
    summarise(
      median_count = round(median(count), 0),
      mean_count = round(mean(count), 0)
    )
  p  = ggplot(long_data, aes(x = database, y = count)) +
    geom_boxplot(width = 0.5, fill = "steelblue", alpha = 0.7, outlier.shape = NA) + 
    
    # 添加合并的统计标签
    geom_text(data = summary_stats, 
              aes(x = database, y = max(long_data$count) * 1.1, 
                  label = paste0("\nM:", mean_count)),
              size = 2.8, color = "black") +
    
    labs(x = "Database", y = "FGS Count") +
    theme_classic() + 
    scale_y_log10(
      breaks = c(1, 10, 100, 1000),
      labels = c("1", "10", "100", "1000")
    )+    theme(axis.text.x = element_text(angle = 90, hjust = 1))
  
  
  ggsave(p, file = './boxplot_detectedTermsNumbers.pdf',width= 3.5, height = 3)

}
####
#Fig2B Gene numbers per FGS
####

freqTerms = freqTermsNumber %>% list.rbind() %>% data.frame() 
freqTerms[freqTerms$Freq>3,] %>% dim
summary_stats <- freqTerms[freqTerms$Freq>3,] %>%
  group_by(DB) %>%
  summarise(
    median_Freq = round(median(Freq), 0),  
    mean_Freq = round(mean(Freq), 0)      
  )
max_values <- freqTerms[freqTerms$Freq>3,] %>%
  group_by(DB) %>%
  summarise(max_Freq = max(Freq))
summary_stats <- summary_stats %>%
  left_join(max_values, by = "DB") %>%
  mutate(label_y = max_Freq * 1.1)  #

p = ggplot(freqTerms[freqTerms$Freq>3,], aes(x = DB, y = Freq)) +
  geom_boxplot(width = 0.5, fill = "steelblue", alpha = 0.7,outlier.shape = NA) +
  geom_text(data = summary_stats, 
            aes(x = DB, y = 500, 
                label = paste0("M:", mean_Freq)),
            size = 2.8, color = "black") +
  
  xlab('') +  ylab('Gene Size') +
  theme_classic() +
   scale_y_log10(
     breaks = c(1, 10, 100,1000),
     labels = c("1", "10", "100",'1000')
   ) + theme(axis.text.x = element_text(angle = 90, hjust = 1)) +
   coord_cartesian(ylim = c(1, 500)) 
ggsave(p, file = './boxPlot_geneSetSize.pdf',width= 3.5, height = 3)

####
#Fig2c. Jaccard similarity
####
if(F){
  library(ggplot2)
  library(dplyr)
  
  similarity_dt <- readRDS("geneSet_similarity.rds")

  p = ggplot(similarity_dt, aes(x = jaccard)) +
    geom_density(
      fill = "#2E86AB",      
      color = "#1B4F72",     
      alpha = 0.7           
    ) +
     geom_vline(
      xintercept = mean(rclass$jaccard, na.rm = TRUE),
      color = "#E74C3C",
      linetype = "dashed",
      size = 1,
      alpha = 0.8
    ) +
    annotate(
      "text",
      x = mean(rclass$jaccard, na.rm = TRUE) + 0.1,
      y = 0.8 * max(density(rclass$jaccard)$y, na.rm = TRUE),
      label = paste("Mean =", round(mean(rclass$jaccard, na.rm = TRUE), 3)),
      color = "#E74C3C",
      size = 4,
      fontface = "bold"
    ) +
    theme_minimal() +
    theme(
      panel.grid.minor = element_blank(),  
      plot.title = element_text(
        size = 16, 
        face = "bold", 
        hjust = 0.5,
        margin = margin(b = 20)
      ),
      axis.title = element_text(size = 12, face = "bold"),
      axis.text = element_text(size = 10),
      legend.position = "none"
    ) +
    labs(
      x = "Jaccard Index",
      y = "Density",
      title = "Distribution of Jaccard Index(KEGG RClass)",
      subtitle = paste("n =", nrow(rclass), "observations")
    ) +
    scale_x_continuous(limits = c(0, max(rclass$jaccard, na.rm = TRUE) * 1.1)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.1)))
}

###
# Fig2d
###
if(F){
  library(ggplot2)
  library(ggridges)
  library(readr)
  da <- read_csv("./densityPlot_GeneSetFrequencyDistribution.csv")
  da$DB <- factor(
    da$DB,
    levels = c( "KEGG_Reaction","KEGG_rclass","KEGG_Pathway", "KEGG_Module",
                "EC","GOs","COG_terms" )
  )
  p <- ggplot(
    da,
    aes(
      x = Freq/1000,
      y = DB,
      fill = after_stat(density)
    )
  ) +
    stat_density_ridges(
      geom = "density_ridges_gradient",
      calc_ecdf = TRUE,
      color = NA,
      scale = 1.2,
      rel_min_height = 0.001
    ) +
    scale_fill_gradientn(
      name = "Density",
      colors = c("#534B96", "#67C1A5", "#E6F59A", "#FEDB89", "#F56D45", "#9F0042")
    ) +
    
    xlab("Species Numbers(x1000)") +
    ylab("Database") +
    theme_classic() +
    theme(
      axis.title.x = element_text(hjust = 0.5, size = 10, face = "bold"),
      axis.title.y = element_text(size = 10, face = "bold"),
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 10, color = "black"),
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.background = element_rect(fill = "white")
    )}


####
#Fig2e
####
library(rtracklayer)
freqGeneSet = read.csv('.//densityPlot_GeneSetFrequencyDistribution.csv')
freqGeneSet$pct = freqGeneSet$Freq/4644
dfG = lapply(unique(dir('./gtf/')), function(x){
  tmp = import(paste0('./gtf/',x),format = "gff") %>% as.data.frame()
  tmp = tmp[,c('ID','Name')] 
  tmp$Name = ifelse(is.na(tmp$Name),tmp$ID,tmp$Name)
  gc()
  return(tmp)
}) %>% list.rbind() %>% data.frame()
freqG = dfG$Name %>% table() %>% data.frame()
freqG$pct = freqG$Freq/4744
freqG %>% head
freqGeneSet %>% head

freqGeneSet$class = 'FGS'
freqG$class = 'Gene'
df = rbind(freqGeneSet[,c('pct','class')],freqG[,c('pct','class')])
library(scales)
p = ggplot(df, aes(x = class,y =pct)) +geom_boxplot(fill = 'grey', outlier.shape = NA) +
  theme_classic() + stat_compare_means( ) +ylab('Percentage(%) across species') +
   scale_y_continuous(
     trans = scales::logit_trans(),
     breaks = c(0.001, 0.01, 0.05, 0.1, 0.2, 0.5),
     labels = percent_format(accuracy = 0.1)
   ) 






