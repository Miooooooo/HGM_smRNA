if(F){
  library(vegan)
  library(utils)
  library(scuttle)
  library(cluster)
  library(RANN)
  library(ggpubr)
  library(dplyr)
  library(KEGGREST)
  library(openxlsx)
  library(rstatix)
  library(pheatmap)
  library(monocle)
  devtools::load_all("./smFGSS")  
}

ind = dir('./DATA/')
seuList = lapply(ind, function(x){
  print(x)
  pth = paste0('./DATA/',x,'/GeneFull\\newFiltered')
  counts = Read10X(pth, gene.column = 1, unique.features = T) 
  id = gsub('_Solo.out','',x)
  seu = CreateSeuratObject(counts, min.cells = 1,min.features = 5, project = id)
  seu = transIDToSymbol(seu)
  return(seu)
})

seuAll = merge(seuList[1][[1]],seuList[2:length(seuList)])
seuAll$cellID = row.names(seuAll@meta.data)
out_nFeature <- isOutlier(seuAll$nFeature_RNA, nmads = 3, log=TRUE,type = "both")
out_nCount   <- isOutlier(seuAll$nCount_RNA,   nmads = 3, log=TRUE,type = "both")
seuAll <- subset(seuAll, cells = colnames(seuAll)[!(out_nFeature | out_nCount)])
p = VlnPlot(seuAll, features = c('nFeature_RNA','nCount_RNA'), pt.size = 0) + NoLegend() +xlab('afterQC')

freqSpeices = seuAll$species %>% table %>% data.frame() 
names(freqSpeices)[1] = 'ID'
cuts = c(1,3,5,10,50,100)
freqBar = lapply(cuts, function(x){
  c(nrow(freqSpeices[freqSpeices$Freq>=x,]),paste0('>=',x))
}) %>% list.rbind() %>% data.frame()
names(freqBar) = c('cellNUmber','cutoff')
freqBar$cellNUmber = as.numeric(freqBar$cellNUmber)
freqBar$cutoff = factor(freqBar$cutoff, levels = c( ">=1",">=3",">=5",">=10",">=50",">=100"))

p = ggplot(freqBar, aes(x = cutoff,y = cellNUmber, fill = cutoff)) +
  geom_bar(stat = 'identity')+xlab('Cell number threshold') +
  ylab('Species Numbers') + geom_text(aes(label = cellNUmber, vjust = 0.5)) +
  theme_bw() +scale_fill_nejm() + NoLegend() +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()) +
  theme(axis.text.x = element_text(color = "black"),
        axis.text.y = element_text(color = "black")) +
  scale_fill_manual(values = c('#bc3c29','#0072b5','#e18727','#20854e','#7876b1','#6f99ad'))
seuCore = subset(seuAll, species %in% freqSpeices[freqSpeices$Freq>=100,]$.)
species_composition <- seuCore@meta.data %>%
  filter(!is.na(sampID)) %>%
  group_by(sampID, species) %>%
  summarise(cell_count = n(), .groups = 'drop') %>%
  pivot_wider(
    names_from = species,
    values_from = cell_count,
    values_fill = 0
  )
sample_species_matrix <- species_composition %>%
  column_to_rownames("sampID") %>%
  as.matrix()
sample_groups <- seuCore@meta.data %>%
  filter(!is.na(sampID)) %>%
  group_by(sampID) %>%
  summarise(group = dplyr::first(group), .groups = 'drop')
distance_matrix <- vegdist(sample_species_matrix, method = "bray")
mds_result <- cmdscale(distance_matrix, k = 2, eig = TRUE)
mds_coords <- as.data.frame(mds_result$points)
colnames(mds_coords) <- c("MDS1", "MDS2")
mds_data <- mds_coords %>%
  rownames_to_column("sampID") %>%
  left_join(sample_groups, by = "sampID") %>%
  mutate(group = factor(group))
explained_variance <- mds_result$eig / sum(mds_result$eig) * 100
actual_groups <- unique(mds_data$group)
n_groups <- length(actual_groups)
colors <- if (n_groups <= 8) brewer.pal(n_groups, "Set2") else rainbow(n_groups)
mds_plot <- ggplot(mds_data, aes(x = MDS1, y = MDS2, color = group, shape = group)) +
  geom_point(size = 4, alpha = 0.8) +
  scale_color_manual(values = colors, name = "分组") +
  scale_shape_manual(values = 1:n_groups, name = "分组") +
  labs(
    x = paste0("MDS1 (", round(explained_variance[1], 1), "%)"),
    y = paste0("MDS2 (", round(explained_variance[2], 1), "%)")
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10),
    panel.grid.minor = element_blank()
  ) +
  stat_ellipse(aes(group = group), type = "norm", level = 0.95, alpha = 0.2)

####
# run smFGSS
###
site = 'https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-gut/v2.0.2/' 
download_gene_annotations(site =site,species = unique(seuCore$species)) 
geneSet= build_functional_geneset_dictionary(species = unique(seuCore$species), min_genes = 3)  
score_reslut = batch_species_analysis(species_name_list = unique(seuCore$species),ncores = 3, parallel = T,
                                      memory_limit_gb = 10, seurat_all_data = seuCore,functional_geneset_dict = geneSet,
                                      save_result = T)
uniqID = extract_unique_functional_ids(geneSet)
idAnnot = get_functional_terms(unique_ids = uniqID)   
scoreSeu = batch_species_analysis(species_name_list = unique(seuCore$species),ncores=20, parallel = T,
                                  seurat_all_data = seuCore,functional_geneset_dict = geneSet,memory_limit_gb = 100)
scoreAll = merge_batch_species_analysis(result = scoreSeu)
signList <- batch_significance_analysis(
  species_name_list = names(scoreSeu),
  seurat_all_data = seuCore,
  functional_geneset_dict = geneSet,
  existing_scores_list = scoreSeu,  
  sampTimes = 1000,
  parallel = T,
  ncores = 20,
  method = "UCell"  
)  
counts = GetAssayData(scoreAll, assay = 'UCell', slot = "counts")
ucellScore = CreateSeuratObject(counts = counts, meta.data = scoreAll@meta.data)

###
# Construct functional map
###
seuCore = seuCore %>% SCTransform(variable.features.n =4000,vars.to.regress = "nCount_RNA") %>% RunPCA() %>% 
  FindNeighbors(dims = 1:15,k.param = 50) %>% RunUMAP(dims = 1:15 ) %>% FindClusters(resolution = 0.2)
ucellScore@meta.data = left_join(ucellScore@meta.data,seuCore@meta.data[,c('cellID','SCT_snn_res.0.2')])
row.names(ucellScore@meta.data) = ucellScore@meta.data$cellID
Idents(ucellScore) = ucellScore$SCT_snn_res.0.2
mksG = FindAllMarkers(seuCore, only.pos = T, test.use = 'MAST' )
mksFGS = FindAllMarkers(ucellScore, only.pos = T)
annot = data.frame(SCT_snn_res.0.2 = seq(0,18,1),
                   cluster = c('Unknown Function','Polysaccharide Hydrolysis','Oxidative Stress','Carbon Fixation',
                               'BCAAs Degradation','Protein Folding','Starch metabolic','Nitrogen Metabolic', 
                               'Amino Acid Metabolism','Glyoxylate Cycle','Reductive Citrate Cycle',
                               'Glycolytic Process','Bacterial Motility','Nitrate Reduction','Benzoyl-CoA Degradation',
                               'Signal Communication Cells','Proliferation','Sulfite Metabolism','Metal Ion Binding' ))
annot$SCT_snn_res.0.2 = as.character(annot$SCT_snn_res.0.2)
seuCore@meta.data = left_join(seuCore@meta.data,annot) 
row.names(seuCore@meta.data) = seuCore@meta.data$cellID
Idents(seuCore) = seuCore$SCT_snn_res.0.2
cols= c('grey' ,'#11A579', '#DDA853',"#F2C078","#C1DBB3",
        "#D3CA79", '#80BA5A', '#8ACCD5',"#7F8CAA","#9B7EBD",
        '#4F1C51', '#CF1C90', '#f97b72',"#309898","#FFC6C6",
        "#EF88AD","#57B4BA","#BF3131","#1DCD9F")
p = DimPlot(seuCore,raster = F, label = T,pt.size = 0.8) + 
  scale_color_manual(values = cols)

sele =read.xlsx('./sele.xlsx')
genes = sele$Genes %>% unique() %>% na.omit()
p1 = DotPlot(seuCore, features =genes, dot.scale = 8.5,scale.by = 'size') +
  scale_color_gradientn(colors = c("white", "white","#FF9149")) +
  coord_flip()
feats = unique(sele$Score) %>% na.omit()
p2 = DotPlot(ucellSeu, features = feats, dot.scale = 8.5, scale.by = 'size') +
  scale_color_gradientn(colors = c("white","white", "#60B5FF")) +
  coord_flip() +xlab('UCell') +ylab('Cluster')
p = p1+p2
seuCore$cellType = seuCore$SCT_snn_res.0.2
metaSub = seuCore@meta.data
ames(linea)[7] = 'species'
metaSub = left_join(metaSub,linea) 
speciesFreq = lapply(unique(metaSub$species), function(x){
  tarDF = metaSub[metaSub$species==x,]
  freqSpe = tarDF$SCT_snn_res.0.2 %>% table %>% data.frame()
  names(freqSpe) = c('names','Freq')
  freqSpe$pct = freqSpe$Freq/sum(freqSpe$Freq)
  freqSpe$cluster = x
  return(freqSpe)
})
speciesFreqDF = speciesFreq %>% list.rbind() %>% data.frame()
speciesFreqDFWide = speciesFreqDF[,-2] 
speciesFreqDFWide = dcast(as.data.table(speciesFreqDFWide),names~cluster,value.var = 'pct')
speciesFreqDFWide[is.na(speciesFreqDFWide)] =0
speciesFreqDFWide = as.data.frame(speciesFreqDFWide) 
row.names(speciesFreqDFWide) = speciesFreqDFWide[,1]
speciesFreqDFWide = speciesFreqDFWide[,-1]
annot = metaSub[,c(24:29,5)] %>% unique()
annot = annot[,-1] 
row.names(annot) = annot$species
annot = annot[,-6]
my_color = colorRampPalette(c("white", "#337357", "#337357", "#337357", "#DDA853","#DDA853"))(100)
p1 = pheatmap::pheatmap(speciesFreqDFWide,color = my_color,cluster_rows = T)
df = metaSub[,c(5,20)]
freq = lapply(unique(df$species), function(x){
  fin = df[df$species==x,]$group %>% table() %>% data.frame()
  fin$pct = fin$Freq/sum(fin$Freq)
  names(fin)[1] = 'group'
  fin$species = x
  return(fin)
}) %>% list.rbind() %>% data.frame()
freq$pct = freq$pct %>% as.numeric()
sele = freq$species %>% table
sele = names(sele[sele==1])
freq[freq$species %in%sele,]
df = data.frame(group = c(rep('Health',11),'PD'),
                Freq = c(0,0,0,0,0,0,0,0,0,0,0,0),
                pct = c(0,0,0,0,0,0,0,0,0,0,0,0),
              species =c('Megasphaera elsdenii','Porphyromonas sp900538385','CAG-95 sp900066375','Desulfovibrio piger','RC9 sp900769905','Treponema_D sp900769975','CAG-353 sp900066885',
                           'Sutterella wadsworthensis','Parabacteroides sp900549585','Faecalibacterium sp900551435','Dorea formicigenerans','Desulfovibrio sp900319575')) 
freq = rbind(df,freq)
freq$species = factor(freq$species, levels = ordered_cols)
p2 = ggplot(freq,aes(x = species,y = group, fill = pct)) +
  geom_tile() +scale_fill_gradient2(low = "#5F99AE", mid = "white", high = "#EF9651", midpoint = 0.5) +
  theme_minimal() + theme(axis.text.x = element_text(angle = 90)) + xlab('') +
  ylab('')
p1 = as.ggplot(p1)
p1+p2

###
# cluster informed DE signals
###
## gene
degS = lapply(unique(seuCore$cellType), function(x){
  obj = subset(seuCore,cellType==x)
  Idents(obj) = obj$group
  fin = FindMarkers(obj, ident.1 = 'PD', ident.2 = 'Health',test.use = 'MAST')  
  fin$gene = row.names(fin)
  fin$cluster = x
  print(x)
  fin$pairs = 'PD_Health'
  return(fin)
}) %>% list.rbind() %>% data.frame()
degFGS = lapply(unique(ucellScore$SCT_snn_res.0.2), function(x){
  obj = subset(ucellScore,SCT_snn_res.0.2==x)
  Idents(obj) = obj$group
  fin = FindMarkers(obj, ident.1 = 'PD', ident.2 = 'Health')  
  fin$gene = row.names(fin)
  fin$cluster = x
  print(x)
  fin$pairs = 'PD_Health'
  return(fin)
}) %>% list.rbind() %>% data.frame()

#### multiple Gene
degsPD = lapply(degS, function(x){
  fin = x[x$cluster == 'PD',]
  return(fin)
}) %>% list.rbind() %>% data.frame()
pdG = degsPD$gene %>% table() %>% data.frame() 
degsHealth = lapply(degS, function(x){
  fin = x[x$cluster == 'Health',]
  return(fin)
}) %>% list.rbind() %>% data.frame()
htG = degsHealth$gene %>% table() %>% data.frame() 
names(pdG)[1] = 'gene'
names(htG)[1] = 'gene'
pdG_uniq = setdiff(pdG$gene,htG$gene) %>% as.character()
htG_uniq = setdiff(htG$gene,pdG$gene) %>% as.character()
pdG$gene = as.character(pdG$gene)
htG$gene = as.character(htG$gene)
pdG$cluster = 'PD'
htG$cluster = 'Health'
deG = rbind(pdG,htG)
deG = deG[deG$gene %in% c(pdG_uniq,htG_uniq),]

#### FGS
degsPD = lapply(degFGS, function(x){
  fin = x[x$cluster == 'PD',]
  return(fin)
}) %>% list.rbind() %>% data.frame()
pdFGS = degsPD$gene %>% table() %>% data.frame() 
degsHealth = lapply(degFGS, function(x){
  fin = x[x$cluster == 'Health',]
  return(fin)
}) %>% list.rbind() %>% data.frame()
htFGS = degsHealth$gene %>% table() %>% data.frame() 
names(pdFGS)[1] = 'FGS'
names(htFGS)[1] = 'FGS'
pdFGS_uniq = setdiff(pdFGS$FGS,htFGS$FGS) %>% as.character()
htFGS_uniq = setdiff(htFGS$FGS,pdFGS$FGS) %>% as.character()
pdFGS$gene = as.character(pdFGS$gene)
htFGS$gene = as.character(htFGS$gene)
pdFGS$cluster = 'PD'
htFGS$cluster = 'Health'
deFGS = rbind(pdFGS,htFGS)
deFGS = deFGS[deFGS$gene %in% c(pdFGS_uniq,htFGS_uniq),]
deFGS$description = get_functional_terms(unique_ids = deFGS$FGS)

top_n_gene <- 10
seleGsUP <- deG %>%
  filter(cluster == "PD") %>%
  arrange(desc(Freq)) %>%
  slice_head(n = top_n_gene) %>%
  pull(gene)
seleGsDown <- deG %>%
  filter(cluster == "Health") %>%
  arrange(desc(Freq)) %>%
  slice_head(n = top_n_gene) %>%
  pull(gene)
top_n_fgs <- 10
degsUP <- deFGS %>%
  filter(cluster == "PD") %>%
  arrange(desc(Freq)) %>%
  slice_head(n = top_n_fgs) %>%
  pull(FGS)
degsDown <- deFGS %>%
  filter(cluster == "Health") %>%
  arrange(desc(Freq)) %>%
  slice_head(n = top_n_fgs) %>%
  pull(FGS)
level = c(paste0('HT',seq(1,9,1)),paste0('PD',seq(1,9,1)))
seuCore$sampID = factor(seuCore$sampID, levels = level)
Idents(seuCore) = seuCore$sampID
p1 = DotPlot(seuCore,features = seleGsUP, scale.by = 'size')  +
  scale_color_gradientn(colors  = c('white','white','#B03052','#B03052','#B03052','#B03052')) +
  scale_size(range = c(1, 7)) + xlab('') + 
  theme(axis.text.x = element_text(angle = 90)) +ylab('')
p2 = DotPlot(seuCore,features = seleGsDown, scale.by = 'size')  +
  scale_color_gradientn(colors  = c('white','white','#1C4D8D','#1C4D8D','#1C4D8D')) +
  scale_size(range = c(1, 7)) + xlab('') + 
  theme(axis.text.x = element_text(angle = 90)) +ylab('')
p = p1+p2
level = c(paste0('HT',seq(1,9,1)),paste0('PD',seq(1,9,1)))
ucellSeu$sampID = factor(ucellSeu$sampID, levels = level)
Idents(ucellSeu) = ucellSeu$sampID
p1 = DotPlot(ucellSeu,features = degsUP, scale.by = 'size')  +
  scale_color_gradientn(colors  = c('white','white','white','#B03052','#B03052')) +
  scale_size(range = c(1, 7)) + xlab('') + 
  theme(axis.text.x = element_text(angle = 90)) +ylab('')
p2 = DotPlot(ucellSeu,features = degsDown, scale.by = 'size')  +
  scale_color_gradientn(colors  = c('white','white','white','#1C4D8D','#1C4D8D','#1C4D8D','#1C4D8D')) +
  scale_size(range = c(1, 7)) + xlab('') + 
  theme(axis.text.x = element_text(angle = 90)) +ylab('')
p = p1+p2


####
# Fusicatenibacter saccharivorans monocle analysis
####
ss = 'Fusicatenibacter saccharivorans'
seuCore$speciesF = ifelse(seuCore$species ==ss,ss,'Others')
Idents(seuCore) = seuCore$speciesF
p = DimPlot(seuCore,pt.size = 0.1,label = F,raster = F) +
  scale_color_manual(values = c('lightgrey','darkred'))
scRNA = subset(seuCore,species=='Fusicatenibacter saccharivorans')
scRNA = CreateSeuratObject(counts = scRNA@assays$RNA@counts,
                             meta.data = scRNA@meta.data, min.cells = 1,min.features = 1) 
data = scRNA@assays$RNA@counts
expression_matrix <- GetAssayData(scRNA, assay = 'RNA',slot = 'counts')
cell_metadata <- scRNA@meta.data 
gene_annotation <- data.frame(gene_short_name = rownames(data))
rownames(gene_annotation) <- rownames(data)
pd <- new("AnnotatedDataFrame", data = cell_metadata)
fd <- new("AnnotatedDataFrame", data = gene_annotation)
cds <- newCellDataSet(expression_matrix, phenoData = pd, featureData = fd)
sc_cds <- estimateSizeFactors(cds)
sc_cds <- estimateDispersions(sc_cds)
sc_cds <- reduceDimension(sc_cds,num_dim = 30)
sc_cds <- orderCells(sc_cds)
p1 = plot_cell_trajectory(sc_cds, cell_size = 0.5)+ scale_color_nejm()
p2 = plot_cell_trajectory(sc_cds, color_by = 'Pseudotime', cell_size = 0.5) + scale_color_gradient(low = 'grey',high = '#8E7DBE')
p3 = plot_cell_trajectory(sc_cds, color_by = 'group', cell_size = 0.5)  +  scale_color_manual(values = color)
pseudo = data.frame(cellID = sc_cds$cellID,pseudo = sc_cds$Pseudotime)
pseudo = left_join(pseudo,unique(subsetS@meta.data[,c('cellID','sampID')]))
p1 = ggplot(pseudo, aes(x = pseudo, y = sampID, fill = sampID)) +
  geom_density_ridges(
    scale = 1.3,
    bandwidth = 0.4,
    rel_min_height = 0.01,
    alpha = 0.8,
    color = "white",
    size = 0.3
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.title.y = element_blank(),
    axis.text.y = element_text(size = 10)
  ) +
  labs(
    x = "Pseudotime"
  )
smpFreq = seuCore@meta.data[,c('sampID','species')]
freqRelative=lapply(unique(smpFreq$sampID), function(x){
  fin = smpFreq[smpFreq$sampID==x,]$species %>% table() %>% data.frame()
  fin$sampID = x
  fin$pct = fin$Freq/sum(fin$Freq)
  return(fin)
} ) %>% list.rbind() %>% data.frame()

freqRelative = freqRelative[freqRelative$.==ss,]
freqRelative = freqRelative[,-1]
freqRelative$pct = as.numeric(freqRelative$pct)
p2 = ggplot(freqRelative,aes(x = pct,y  = sampID, fill = sampID)) +
  geom_bar(stat = 'identity') + NoLegend() +
  theme_classic()
p1+p2

Idents(scRNA) = scRNA$group
mks = FindAllMarkers(scRNA, only.pos = T,logfc.threshold = 0.05)[,7] %>% unique()
mks = intersect(mks,row.names(sc_cds))
diff_test_res <- differentialGeneTest(sc_cds[mks,],
                                      fullModelFormulaStr = "~sm.ns(Pseudotime)",
                                      core = 8)
plot_pseudotime_heatmap(sc_cds[mks,],show_rownames = T,num_clusters =3,
                        hmcols = colorRampPalette(rev(brewer.pal(9, "PRGn")))(100))













