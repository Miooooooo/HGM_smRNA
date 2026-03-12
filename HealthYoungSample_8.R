if(F){
  library(scuttle)
  library(cluster)
  library(RANN)
  library(ggpubr)
  library(dplyr)
  library(KEGGREST)
  library(ggridges)
  library(openxlsx)
  library(rstatix)
  library(gghalves)
    devtools::load_all("./smFGSS")  
}
load('./seuList8.RData')
seuList = lapply(seuList, function(seu){
    seu = addMGYGintometaData(seu)  
  clean_meta <- na.omit(seu@meta.data)
  seu <- subset(seu, barcode %in% clean_meta$barcode)
  seu_filtered <- subset(seu, features = rownames(seu)[Matrix::rowSums(GetAssayData(seu, slot = "counts")) > 0])
  return(seu_filtered) })

####
#merge samples & QC
###
seuAll = merge(seuList[1][[1]],seuList[2:length(seuList)]) 
seuAll$cellID = row.names(seuAll@meta.data)
level = c( "HTY1-1", "HTY1-2","HTY2-1" ,"HTY2-2","HTY3-1" ,"HTY3-2","HTY4","HTY5" )
seuAll$orig.ident = factor(seuAll$orig.ident,levels = level)
Idents(seuAll) = seuAll$orig.ident
p1 = VlnPlot(seuAll, features = c('nFeature_RNA','nCount_RNA'), pt.size = 0) + NoLegend() +xlab('beforeQC')
out_nFeature <- isOutlier(seuAll$nFeature_RNA, nmads = 3, log=TRUE,type = "both")
out_nCount   <- isOutlier(seuAll$nCount_RNA,   nmads = 3, log=TRUE,type = "both")
seuAll <- subset(seuAll, cells = colnames(seuAll)[!(out_nFeature | out_nCount)])
p2 = VlnPlot(seuAll, features = c('nFeature_RNA','nCount_RNA'), pt.size = 0) + NoLegend() +xlab('afterQC')
p = p1/p2


#### 
# species frequencies
###
freqS = seuAll@meta.data$genome %>% table() %>% data.frame()
names(freqS)[1] = 'genome'
genomeSele = freqS[freqS$Freq>50,]$genome
seu50 = subset(seuAll, genome %in% genomeSele)
seu50 = CreateSeuratObject(counts = seu50@assays$RNA@counts,meta.data = seu50@meta.data, min.cells = 1,min.features = 1)
if(F){
  thresholds <- c(1, 10, 30, 50, 100)
  df = lapply(thresholds, function(x){
   count_df <- sapply(thresholds, function(t){
      sum(freqS$Freq >= t)
    }) %>%
      data.frame()
   colnames(count_df) <- "Count"
   count_df$Threshold <- paste0('>=',thresholds) 
   count_df$Threshold = factor(count_df$Threshold, levels = c(">=1",">=10", ">=30",">=50",">=100"))
   
   p = ggplot(count_df, aes(x = factor(Threshold), y = Count, fill = Threshold)) +
     geom_bar(stat = "identity") +
     labs(x = "Freq ≥ Threshold",
          y = "Genome Count",
          title = "Genome Count Distribution by Freq Threshold") +
     theme_classic()+ NoLegend()+ xlab('') +
     geom_text(aes(label = Count),vjust = -0.3,size = 4)+
     scale_fill_manual(values = c(
       "#D6EAF8",  
       "#AED6F1",  
       "#5DADE2",  
       "#2E86C1", 
       "#1B4F72" ))
      })
}
####
#Using collapsed gene name
####
seuInt50 = transIDToSymbol(seuAll)
seuInt50 = seuInt50 %>% NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000) %>% 
  FindVariableFeatures( selection.method = "vst", nfeatures = 3000) %>%
  ScaleData(vars.to.regress = "nCount_RNA") %>%
  RunPCA() %>% FindNeighbors(dims = 1:10) %>% FindClusters(resolution = 0.1) %>%  RunUMAP( dims = 1:10)
freqSpecies = seuInt50$species %>% table() %>% data.frame() 
freqSpecies = freqSpecies[order(freqSpecies$Freq,decreasing = T),]
seuInt50@meta.data$species_Sele = ifelse(seuInt50$species %in% as.character( freqSpecies[1:10,1]),seuInt50$species,'others')
df = seuInt50$species_Sele %>% table() %>% data.frame()
df$species_num = paste0(df[,1],'_',df[,2])
names(df)[1] = 'species_Sele'
seuInt50@meta.data = left_join(seuInt50@meta.data,df[,-2])
row.names(seuInt50@meta.data) = seuInt50@meta.data$cellID
level = c("Fusicatenibacter saccharivorans_5215","Phocaeicola coprocola_4678","Neobittarella massiliensis_3993","Megamonas funiformis_3483",
          "Prevotella copri_A_2550","Phocaeicola massiliensis_1623","Phocaeicola dorei_1519","Prevotellamassilia timonensis_1033",
          "Enterocloster sp000431375_718","Clostridium_Q sp003024715_643", "others_8021")
seuInt50$species_num = factor(seuInt50$species_num, levels = level)
Idents(seuInt50) = seuInt50$species_num
colors = c('#ffc0cb','#377eb8','#f781bf','#ff7f00','#4daf4a',
           '#984ea3','#2a9d8f','#a65628','#e9c46a','#66c2a5','#d3d3d3')
p = DimPlot(seuInt50) +NoLegend() +scale_color_manual(values = colors)

####
# Using raw gene ID 
####
seu50 = seuAll %>% NormalizeData(normalization.method = "LogNormalize", scale.factor = 10000)%>% 
  FindVariableFeatures(selection.method = "vst",nfeatures = 5000)  %>%  ScaleData(vars.to.regress = "nCount_RNA") %>%
  RunPCA() %>% FindNeighbors(dims =  1:30) %>% RunUMAP(dims = 1:30, min.dist = 0.2)
if(F){
  seu50@meta.data$cellID = row.names(seu50@meta.data)
  seu50@meta.data = left_join(seu50@meta.data,unique(seuInt50@meta.data[,c('species','species_num')]))
  row.names(seu50@meta.data) =  seu50@meta.data$cellID
  Idents(seu50) = seu50$species_num
  p = DimPlot(seu50) +NoLegend() +scale_color_manual(values = colors)

}

#### 
# knn-based mixing entropy
####
calc_mixing <- function(df, x = "UMAP_1", y = "UMAP_2", label = "orig.ident",
                        k = 30, mode = c("entropy", "other_fraction")) {
  mode <- match.arg(mode)
  X <- as.matrix(df[, c(x, y)])
  lab <- as.factor(df[[label]])
  nn <- RANN::nn2(X, X, k = k + 1)
  idx <- nn$nn.idx[, -1, drop = FALSE]
  neigh_lab <- matrix(lab[idx], nrow = nrow(idx), ncol = ncol(idx))
  if (mode == "other_fraction") {
    self <- as.character(lab)
    other_frac <- rowMeans(neigh_lab != self)
    return(list(mean_mixing = mean(other_frac), per_cell = other_frac))
  }
  if (mode == "entropy") {
    entropy_one <- function(v) {
      p <- table(v) / length(v)
      -sum(p * log(p + 1e-12))
    }
    ent <- apply(neigh_lab, 1, entropy_one)
    return(list(mean_mixing = mean(ent), per_cell = ent))
  }
}

emb_symbol = as.data.frame(Embeddings(seuInt50, "umap")) %>%
  tibble::rownames_to_column("cell") %>%
  left_join(seuInt50@meta.data %>% tibble::rownames_to_column("cell"),
            by = "cell")
emb_ID = as.data.frame(Embeddings(seu50, "umap")) %>%
  tibble::rownames_to_column("cell") %>%
  left_join(seu50@meta.data %>% tibble::rownames_to_column("cell"),
            by = "cell")
mix_symbol = calc_mixing(emb_symbol, k = 30, mode = "entropy", label = 'species')
mix_ID = calc_mixing(emb_ID, k = 30, mode = "entropy", label = 'species')
df_mix_cell = tibble::tibble(
  cell = emb_symbol$cell,
  orig.ident = emb_symbol$species,
  mix_symbol = mix_symbol$per_cell
) %>% inner_join(
    tibble::tibble(
      cell = emb_ID$cell,
      mix_ID = mix_ID$per_cell
    ), by = "cell") %>%
  tidyr::pivot_longer(cols = c(mix_symbol, mix_ID),
                      names_to = "representation",
                      values_to = "mix_entropy") %>%
  mutate(representation = recode(representation, mix_symbol = "symbol", mix_ID = "ID"))
if(F){
  plot_df = df_mix_sample %>%
    tidyr::pivot_longer(cols = c(symbol, ID),
                        names_to = "representation",
                        values_to = "mix_entropy") %>%
    mutate(representation = factor(representation, levels = c("ID", "symbol")))
  p = ggplot(plot_df, aes(x = representation, y = mix_entropy, group = orig.ident)) +
    geom_line(alpha = 0.5) + geom_point(size = 1) +theme_classic() +
    stat_compare_means(aes(group = representation), paired = TRUE, method = 't.test')+
    labs(x = NULL, y = "Mean mixing entropy per sample") 
}

####
# run smFGSS
####
site = 'https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/' 
download_gene_annotations(site =site,species = unique(seuInt50$species)) 
geneSet= build_functional_geneset_dictionary(species = unique(seuInt50$species), min_genes = 3)  
score_reslut = batch_species_analysis(species_name_list = unique(seuInt50$species),ncores = 3, parallel = T,
                                      memory_limit_gb = 10, seurat_all_data = seuInt50,functional_geneset_dict = geneSet,
                                      save_result = T)
uniqID = extract_unique_functional_ids(geneSet)
idAnnot = get_functional_terms(unique_ids = uniqID)   
scoreSeu = batch_species_analysis(species_name_list = unique(seuInt50$species),ncores=20, parallel = T,
                                  seurat_all_data = seuInt50,functional_geneset_dict = geneSet,memory_limit_gb = 100)
scoreAll = merge_batch_species_analysis(result = scoreSeu)
signList <- batch_significance_analysis(
  species_name_list = names(scoreSeu),
  seurat_all_data = seuInt50,
  functional_geneset_dict = geneSet,
  existing_scores_list = scoreSeu,  
  sampTimes = 1000,
  parallel = T,
  ncores = 20,
  method = "UCell"  
)  


###
# compare gene and FGSs frequency among individuals
###
genesExp = lapply(unique(seuInt50$human), function(x){
  seu = subset(seuInt50,human==x)
  counts_matrix <- GetAssayData(seu, assay = 'RNA', slot = "counts")
  gene_totals <- Matrix::rowSums(counts_matrix)
  fin = data.frame(genes = names(gene_totals[gene_totals > 0]), human = x) 
  return(fin)
})  
genesExpDF = list.rbind(genesExp) %>% data.frame()
freqGenes = genesExpDF$genes%>% table() %>% data.frame()
freqG = freqGenes$Freq %>% table() %>% data.frame() 
names(freqG) = c('SampleNumbers','Freq')
p1 = ggplot(freqG,aes(x = SampleNumbers,y = Freq)) +
  geom_bar(stat = 'identity', width = 0.5, fill = '#C9B59C') +xlab('Individual Numbers') +ylab('') +
  ggtitle('Expressed Genes Numbers Distribution') +
  geom_text(aes(label = Freq),  vjust = -0.3, size = 3.5  ) +
  theme_classic()
counts = GetAssayData(scoreAll, assay = 'UCell', slot = "counts")
ucellScore = CreateSeuratObject(counts = counts, meta.data = scoreAll@meta.data)
funcExp = lapply(unique(ucellScore$human), function(x){
  seu = subset(ucellScore,human==x)
  counts_matrix <- GetAssayData(seu, assay = 'RNA', slot = "counts")
  gene_totals <- Matrix::rowSums(counts_matrix)
  fin = data.frame(genes = names(gene_totals[gene_totals > 0]), human = x) 
  return(fin)
})  
funcExpDF = list.rbind(funcExp) %>% data.frame()
freqFunc = funcExpDF$genes%>% table() %>% data.frame()
freqF =freqFunc$Freq %>% table() %>% data.frame()    
names(freqF) = c('SampleNumbers','Freq')
p2 = ggplot(freqF,aes(x = SampleNumbers,y = Freq)) +
  geom_bar(stat = 'identity', width = 0.5, fill = '#5D866C') +xlab('Individual Numbers') +ylab('') +
  ggtitle('Expressed FGSS Numbers Distribution') +
  geom_text(aes(label = Freq),  vjust = -0.3, size = 3.5  ) +
  theme_classic()
p = p1+p2

####
# Ridge plots show the distributions of FGSs across species and samples 
####
df = lapply(names(geneSet), function(x){
  ss = x
  x = geneSet[ss][[1]]
  fin = lapply(names(x),function(y){
    tar = x[y][[1]]
    names(tar) = c('gene','func')
    tar$DB = y
    return(tar)
  }) %>% list.rbind() %>% data.frame()
  fin$ss = ss
  return(fin)
  
}) %>% list.rbind() %>% data.frame()
dfSimp = df[,-1] %>% unique()
freqSpecies = dfSimp$func %>% table() %>% data.frame()
names(freqSpecies) = c('func','freq')
freqSpecies = left_join(freqSpecies, unique(dfSimp[,c(1:2)]))
ggplot(freqSpecies,aes(y = DB,x = freq)) 
p1 = ggplot(freqSpecies,aes(x = freq, y = DB)) +
  geom_density_ridges() + ylab('') +
  theme_ridges() +xlab('Species Numbers')
### 在样本间检测到的频数分布
samp = lapply(unique(seuInt50$orig.ident), function(x){
  meta = seuInt50@meta.data
  meta = meta[meta$orig.ident==x,]
  ss = unique(meta$species)
  fin = dfSimp[dfSimp$ss %in%ss,]
  fin$sampID = x
  fin = fin[,-3] %>% unique()
  return(fin)
})  %>% list.rbind() %>% data.frame()
freqSamp = samp$func %>% table() %>% data.frame()
names(freqSamp) = c('func','freq')
freqSamp = left_join(freqSamp, unique(dfSimp[,c(1:2)]))
p2 = ggplot(freqSamp,aes(x = freq, y = DB)) +
  geom_density_ridges() + ylab('') +
  theme_ridges() +xlab('Sample Numbers')
p = p1+p2


####
# Ridge plots show the distributions of FGSs across species and samples 
####
df = lapply(names(geneSet), function(x){
  ss = x
  x = geneSet[ss][[1]]
  fin = lapply(names(x),function(y){
    tar = x[y][[1]]
    names(tar) = c('gene','func')
    tar$DB = y
    return(tar)
  }) %>% list.rbind() %>% data.frame()
  fin$ss = ss
  return(fin)
  
}) %>% list.rbind() %>% data.frame()
dfSimp = df[,-1] %>% unique()
freqSpecies = dfSimp$func %>% table() %>% data.frame()
names(freqSpecies) = c('func','freq')
freqSpecies = left_join(freqSpecies, unique(dfSimp[,c(1:2)]))
ggplot(freqSpecies,aes(y = DB,x = freq)) 
p1 = ggplot(freqSpecies,aes(x = freq, y = DB)) +
  geom_density_ridges() + ylab('') +
  theme_ridges() +xlab('Species Numbers')
### 在样本间检测到的频数分布
samp = lapply(unique(seuInt50$orig.ident), function(x){
  meta = seuInt50@meta.data
  meta = meta[meta$orig.ident==x,]
  ss = unique(meta$species)
  fin = dfSimp[dfSimp$ss %in%ss,]
  fin$sampID = x
  fin = fin[,-3] %>% unique()
  return(fin)
})  %>% list.rbind() %>% data.frame()
freqSamp = samp$func %>% table() %>% data.frame()
names(freqSamp) = c('func','freq')
freqSamp = left_join(freqSamp, unique(dfSimp[,c(1:2)]))
p2 = ggplot(freqSamp,aes(x = freq, y = DB)) +
  geom_density_ridges() + ylab('') +
  theme_ridges() +xlab('Sample Numbers')
p = p1+p2


####
# compare 5 methods kendalls correlations
####
fs = grep('\\.csv',dir('./kendall/'),value = T)
kendallMthod5 = lapply(fs, function(x){
  file = paste0('./kendall/',x)
  df = read.csv(file )
  df$species = gsub('_summary.csv','',x)
  df = df[,c(1:4,6)]
  return(df)  
})   %>% list.rbind() %>% data.frame()
kendallMthod5$MethodPaired = paste0(kendallMthod5$Method1,'-',kendallMthod5$Method2) 
if(F){
  #### AUCell VS others
  df = kendallMthod5[kendallMthod5$Method1=='AUCell',]
  if(F){
    
    P1 = ggplot(df,aes(x = Method2, y = Mean_Kendall, fill = Method2, group = Method2)) +
      geom_half_violin(aes(side = "l"), position=position_nudge(x=-0.08),
                       adjust=1.2,trim=F,alpha=0.4, linetype = 'dashed') +  
      geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.8) +  
      facet_wrap(~Method1, nrow = 1, scales = "free_x") +  
      scale_fill_viridis_d(alpha = 0.8) +  
      theme_classic() +
      theme(
        strip.text = element_text(size = 12, face = "bold"),  
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10), 
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "bottom",  
        panel.spacing = unit(0.5, "lines") 
      ) +
      labs(
        x = "Method2",
        y = "Median Kendall",
        fill = "Method1",
        title = "Distribution of Mean Kendall by Methods"
      ) +NoLegend()
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2!='UCell',]$Mean_Kendall,alternative = 'greater') ### p-value < 2.2e-16
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2=='JASMINE',]$Mean_Kendall,alternative = 'greater') ### p-value =0.007628
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2=='singscore',]$Mean_Kendall,alternative = 'greater') ### p-value < 2.2e-16
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2=='ssgsea',]$Mean_Kendall,alternative = 'greater') ### p-value < 2.2e-16
    
    
  }
  #### singscore vs others
  df = kendallMthod5[kendallMthod5$Method1=='singscore' | kendallMthod5$Method2=='singscore',]
  df[df$Method2=='singscore',]$Method2 = df[df$Method2=='singscore',]$Method1  
  df$Method1 = 'singscore'
  if(F){
    P2 = ggplot(df,aes(x = Method2, y = Mean_Kendall, fill = Method2, group = Method2)) +
      geom_half_violin(aes(side = "l"), position=position_nudge(x=-0.08),
                       adjust=1.2,trim=F,alpha=0.4, linetype = 'dashed') +  
      geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.8) +  
      facet_wrap(~Method1, nrow = 1, scales = "free_x") +  
      scale_fill_viridis_d(alpha = 0.8) +  
      theme_classic() +
      theme(
        strip.text = element_text(size = 12, face = "bold"), 
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),  
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "bottom",  
        panel.spacing = unit(0.5, "lines") 
      ) +
      labs(
        x = "Method2",
        y = "Median Kendall",
        fill = "Method1",
        title = "Distribution of Mean Kendall by Methods"
      ) +NoLegend()
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2!='UCell',]$Mean_Kendall,alternative = 'greater') ### p-value = 3.08e-16
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2=='JASMINE',]$Mean_Kendall,alternative = 'greater') ### p-value =0.006467
    
  }
  
  ####JASMINE vs others
  df = kendallMthod5[kendallMthod5$Method1=='JASMINE' | kendallMthod5$Method2=='JASMINE',]
  df[df$Method2=='JASMINE',]$Method2 = df[df$Method2=='JASMINE',]$Method1  
  df$Method1 = 'JASMINE'
  if(F){
    P3 = ggplot(df,aes(x = Method2, y = Mean_Kendall, fill = Method2, group = Method2)) +
      geom_half_violin(aes(side = "l"), position=position_nudge(x=-0.08),
                       adjust=1.2,trim=F,alpha=0.4, linetype = 'dashed') + 
      geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.8) + 
      facet_wrap(~Method1, nrow = 1, scales = "free_x") +  
      scale_fill_viridis_d(alpha = 0.8) +  
      theme_classic() +
      theme(
        strip.text = element_text(size = 12, face = "bold"),  
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),  
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "bottom",  
        panel.spacing = unit(0.5, "lines")  
      ) +
      labs(
        x = "Method2",
        y = "Median Kendall",
        fill = "Method1",
        title = "Distribution of Mean Kendall by Methods"
      ) +NoLegend()
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2!='UCell',]$Mean_Kendall,alternative = 'greater') ### p-value < 2.2E-16
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2=='AUCell',]$Mean_Kendall,alternative = 'greater') ### p-value < 2.2E-16
    
  }
  
  ####ssGSEA vs others
  df = kendallMthod5[kendallMthod5$Method1 =='ssgsea' | kendallMthod5$Method2=='ssgsea',]
  df[df$Method2=='ssgsea',]$Method2 = df[df$Method2=='ssgsea',]$Method1  
  df$Method1 = 'ssgsea'
  if(F){
    P4 = ggplot(df,aes(x = Method2, y = Mean_Kendall, fill = Method2, group = Method2)) +
      geom_half_violin(aes(side = "l"), position=position_nudge(x=-0.08),
                       adjust=1.2,trim=F,alpha=0.4, linetype = 'dashed') +  
      geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.8) + 
      facet_wrap(~Method1, nrow = 1, scales = "free_x") +  
      scale_fill_viridis_d(alpha = 0.8) +  
      theme_classic() +
      theme(
        strip.text = element_text(size = 12, face = "bold"),  
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),  
        axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12, face = "bold"),
        legend.position = "bottom", 
        panel.spacing = unit(0.5, "lines")  
      ) +
      labs(
        x = "Method2",
        y = "Median Kendall",
        fill = "Method1",
        title = "Distribution of Mean Kendall by Methods"
      ) +NoLegend()
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2!='UCell',]$Mean_Kendall,alternative = 'greater') ### p-value = 1.165e-05
    wilcox.test(df[df$Method2=='UCell',]$Mean_Kendall,df[df$Method2=='JASMINE',]$Mean_Kendall,alternative = 'greater') ### p-value = 0.02995
    
  }
  P = P1+P2+P3+P4
}


####
# calculate species specific genes and FGS
####
Idents(seuInt50) = seuInt50$species
Idents(ucellScore) = ucellScore$species
mksG = FindAllMarkers(seuInt50,only.pos = T, test.use = 'MAST')
mksFGS = FindAllMarkers(ucellScore,only.pos = T, test.use = 'wilcox.test')
Idents(seuInt50) = seuInt50$species_num
ucellScore@meta.data= left_join(ucellScore@meta.data,seuInt50@meta.data[,c('cellID','species_num')])
row.names(ucellScore@meta.data) = ucellScore@meta.data$cellID
Idents(ucellScore) = ucellScore$species_num
top10 = read.xlsx('./top10Species.xlsx')
p = DotPlot(ucellScore,features = c(unique(top10$geneRaw)), scale.by = 'size') +coord_flip() +
  theme(axis.text.x = element_text(angle = 90))+ 
  scale_color_gradientn(colors =  c('white','white','#4A70A9','#4A70A9'))
### Genes
genes = lapply((unique(top10$cluster)), function(x){
  df = geneSet[x][[1]]
  df = lapply(df, function(x){
    df = as.data.frame(x)
    names(df) = c('id','gene')
    df$id = unlist(df$id) %>% as.character()
    df$gene = unlist(df$gene) %>% as.character()
    return(df)
  })  %>% list.rbind() %>% data.frame()
  genes = df[df$gene %in%top10[top10$cluster==x,]$gene,]
  genes$species = x
  return(genes)
}) %>% list.rbind() %>% data.frame()
p = DotPlot(seuInt50,features = unique(genes$id), scale.by = 'size') +coord_flip() +
  theme(axis.text.x = element_text(angle = 90))+ xlab('')+ylab('')+
  scale_color_gradientn(colors =  c('white','white','white','#658C58','#658C58'))
####
# selected low abundance species
####
ss = 'Limosilactobacillus fermentum'
seuInt50@meta.data$species_Sele= ifelse(seuInt50$species==ss,seuInt50$species,'others')
Idents(seuInt50) = seuInt50$species_Sele
ref = read.xlsx('./LimosilactobacillusFermentum.xlsx')
### Score
ucellScore$species = as.character(ucellScore$species)
ucellScore@meta.data$species_Sele= ifelse(ucellScore$species==ss,ucellScore$species,'others')
ucellScore@meta.data$species_Sele = as.character(ucellScore@meta.data$species_Sele)
Idents(ucellScore) = ucellScore$species_Sele
if(F){
  p =VlnPlot(
    ucellScore,
    features = feature,
    stack = TRUE,
    fill.by = "ident" 
  ) +scale_fill_manual(values = c("#A376A2",'#A376A2')) +  
    theme_classic() + NoLegend() + ylab("") +
    theme(
      axis.title = element_text(size = 14, face = "bold"),
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5)    ) 
  p$layers[[1]]$aes_params$colour <- NA
}







