# Porthmeus
# 25.03.26

# - [x] growth rate of Prevotella across timepoints
# - [x] PTR of Bacteroides eggerthii and Fusicatenibacter saccharivorans
# - [x] fluxes for exchange for D-galacturonate, 1,3-propandiol in patients vs. HC combined time points 
# - [x] fluxes single time points for  D-galacturonate, 1,3-propandiol, formate, glycerine
# - [ ] cross feeding of adenosine combined time points HC vs. patients

# libraries
require(data.table)
require(ggplot2)

# variables
rsrc.dir <- file.path("..","resources")
res.dir <- file.path("..","results")
colors <- c("P" = "#fab985ff", "K" = "#88bbe0ff")

# load data
fluxData <- fread(file.path(res.dir, "fluxDataRaw_01cutoff.csv.gz"))
meta <- fread(file.path(res.dir, "rosetta_stone_w_clinical.csv"))
fluxData <- merge(fluxData, meta, by.x = "sample", by.y = "external_name")
bin2tax2 <- fread(file.path(rsrc.dir, "21012026_bin_annotation_table_Kraken&GTDKtk.csv"))
ptr <- fread(file.path(rsrc.dir, "poom_log2ptr.csv"))
 
# plot Prevotella growth rates
plotData <- fluxData[Model_prefix != "EX" & grepl("EX_cpd11416_c0", rxn),]
# add bin name and taxonomy to modeling data
abund <- fread(file.path(res.dir, "abundenceData_01cutoff.csv.gz"))
plotData <- merge(plotData, abund[,.(sample, Model_prefix = index, name)], by = c("sample","Model_prefix"), all.x = TRUE)
plotData <- merge(plotData, meta, by.x = "sample", by.y = "external_name")
plotData <- merge(plotData, bin2tax2[,.(bin, species)], by.x = "name",by.y="bin")
plotData2 <- plotData[species == "Prevotella sp003447235",]
plotData2[,time := gsub("T","AN T", time)]

prevotella_growth <- ggplot(plotData2[tp3 !="",], aes(x=time, flux))+
    geom_boxplot(aes(fill = group)) +
    scale_fill_manual(values = colors)+
#    geom_jitter(height = 0, width = 0.2, color = "gray40", size =2)+
    theme_classic() +
    theme(legend.position = "none")+
    labs(x= "Group", y = "Predicted growth rate")

# plot PTR results
colnames(ptr)[1] <- "bin"
ptr <- melt(ptr, id.var = "bin", value.name = "log2PTR", variable.name = "sample")
ptr <- ptr[!is.na(log2PTR),]
ptr <- merge(ptr, bin2tax2[,.(bin, species)], by = "bin")
ptr.plt <- ptr[species %in% c("Fusicatenibacter saccharivorans",
                              "Bacteroides eggerthii"),]
ptr.plt[,sample := gsub("(.*)_R[1-2]_knead.*","\\1",sample)]
meta[,sample := gsub("(.*)_PlusPFP_bracken","\\1", file_name)]
ptr.plt <- merge(ptr.plt, meta, by = "sample")
ptr.plt[, time := gsub("T","AN T", time)]

ptr_growth <- ggplot(ptr.plt, aes(x=time, log2PTR))+
    geom_boxplot(aes(fill = group)) +
    scale_fill_manual(values = colors)+
    facet_wrap(~species)+
#    geom_jitter(height = 0, width = 0.2, color = "gray40", size =2)+
    theme_classic() +
    theme(legend.position = "none")+
    labs(x= "Group", y = "log2(PTR)")
ptr_growth

# plot for metabolites combined time
plotData <- fluxData[Model_prefix == "EX",]
plotData <- merge(plotData, meta, by.x = "sample", by.y = "external_name")
metabolites <- fread("https://raw.githubusercontent.com/jotech/gapseq/refs/heads/master/dat/seed_metabolites_edited.tsv")
plotData[,cpd := gsub("EX_(cpd[0-9]*)_[a-z]0","\\1", rxn.clean)]
plotData <- merge(plotData, metabolites[,.(cpd = id, metabolite = name)], by = "cpd")
cpds <- c("cpd00280", "cpd01618")

mets1_plt <- ggplot(plotData[cpd %in% cpds & group != "blank",], aes(x = group, y = sign(flux) *log10(abs(flux)+1)))+
    geom_boxplot(aes(fill = group))+
    facet_wrap(~metabolite, scale = "free_y")+
    scale_fill_manual(values = colors)+
    theme_classic()+
    theme(legend.position = "none")+
    labs(x = "Group", y = "log10(flux+1)")
mets1_plt

cpds <- c("cpd00280", "cpd01618", "cpd00047","cpd00100")
plotData[,time := gsub("T","AN T", time)]

mets2_plt <- ggplot(plotData[cpd %in% cpds & group != "blank",], aes(x = time, y = sign(flux) *log10(abs(flux)+1)))+
    geom_boxplot(aes(fill = group))+
    facet_wrap(~metabolite, scale = "free_y", nrow = 1)+
    scale_fill_manual(values = colors)+
    theme_classic()+
    theme(legend.position = "none")+
    labs(x = "Group", y = "log10(flux+1)")
mets2_plt

# calculate the metabolic exchange between microbes
fluxData.innerExchange <- fluxData[grepl("^M[0-9]*_EX_",rxn), .(flux.abs = sum(abs(flux))), by = .(sample, rxn.clean)]
fluxData.outerExchange <- fluxData[Model_prefix == "EX", .(flux.outer=flux,rxn,sample)]
fluxData.exchange <- merge(fluxData.innerExchange, fluxData.outerExchange, by.x = c("sample","rxn.clean"), by.y = c("sample","rxn"), all.x = TRUE)
fluxData.exchange[is.na(flux.outer), flux.outer := 0]
fluxData.exchange[,flux.inner := (flux.abs - abs(flux.outer))/2]
fluxData.exchange[abs(flux.inner) <1e-6, flux.inner := 0]
fluxData.exchange <- merge(fluxData.exchange, meta, by.x = "sample", by.y = "external_name", all.x = TRUE)
fluxData.exchange[,cpd := gsub("EX_(cpd[0-9]*)_[a-z]0","\\1", rxn.clean)]
fluxData.exchange <- merge(fluxData.exchange, metabolites[,.(cpd = id, metabolite = name)], by = "cpd")


cpds <- metabolites[name == "Adenosine", id]
mets3_plt <- ggplot(fluxData.exchange[cpd %in% cpds & group != "blank",], aes(x = group, y = sign(flux.inner) *log10(abs(flux.inner)+1)))+
    geom_boxplot(aes(fill = group))+
    facet_wrap(~metabolite, scale = "free_y")+
    scale_fill_manual(values = colors)+
    theme_classic()+
    theme(legend.position = "none")+
    labs(x = "Group", y = "log10(flux+1)",title = "Crossfeeding")
mets3_plt

upper <- cowplot::plot_grid(prevotella_growth, ptr_growth, mets1_plt,nrow = 1,rel_widths = c(1,2,2,4,1), labels = "AUTO")
lower <- cowplot::plot_grid(mets2_plt, mets3_plt, nrow = 1, rel_widths = c(4,1), labels = c("E","F"))
all <- cowplot::plot_grid(upper, lower , nrow = 2 )
all
