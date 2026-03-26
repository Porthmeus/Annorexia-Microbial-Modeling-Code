# Porthmeus
# 29.07.25
print(date)

require(data.table)
require(lme4)
require(lmerTest)
require(car)
require(parallel)

# variables
rsrc.dir <- file.path("..","resources")
res.dir <- file.path("..","results")

# functions
testStat <- function(data, formula, splitBy, method = lmer, statsOut = summary, threads = detectCores() - 1){
    data.split <- split(data, by = splitBy)
    cl <- makeForkCluster(threads)
    out <- parLapply(cl = cl, data.split, function(x) {
                         mod <- tryCatch(method(data = x,
                                    formula = formula),
                                        error = function(e){warnings(e)
                                        return(NA)})
                         isSingle <- tryCatch(isSingular(mod),
                                              error = function(e){
                                                  return(FALSE)})
                         if(all(is.na(mod))){
                             return(NA)
                         } else if(isSingle == TRUE){
                             return(NA)
                         } else {
                             return(coef(statsOut(mod)))
                         }})
    stopCluster(cl)
    return(out)
}

testStat2 <- function(data, formula1, formula2 , splitBy, method = lmer, statsOut = summary, threads = detectCores() - 1){
    data.split <- split(data, by = splitBy)
    cl <- makeForkCluster(threads)
    out <- parLapply(cl = cl, data.split, function(x) {
                         mod <- tryCatch(method(data = x,
                                    formula = formula1),
                                        error = function(e){warnings(e)
                                        return(NA)})
                         isSingle <- tryCatch(isSingular(mod),
                                              error = function(e){
                                                  return(FALSE)})
                         if(all(is.na(mod))){
                             return(NA)
                         } else if(isSingle == TRUE){
                             return(NA)
                         } else {
                             x <- cbind(x, residuals = resid(mod))
                             mod <-tryCatch(method(data = x, formula = formula2),
                                            error = function(e){warnings(e)
                                            return(NA)})
                             if(all(is.na(mod))){
                                 return(NA)
                             } else {
                                 return(coef(statsOut(mod)))
                             }
                         }})
    stopCluster(cl)
    return(out)
}

SummarizeStats <- function(stats, keep){
    stats <- stats[!is.na(stats)]
    stats <- lapply(names(stats), function(x) cbind(group = x, coef = keep, as.data.frame(stats[[x]])[keep,]))
    stats <- data.table(do.call(rbind,stats))
    return(stats)
}

# load data
fluxData <- fread(file.path(res.dir, "fluxDataSum_01cutoff.csv.gz"))
meta <- fread(file.path(res.dir, "rosetta_stone_w_clinical.csv"))
fluxData <- merge(fluxData, meta, by.x = "sample", by.y = "external_name")
# remove blank samples and reduce to only output metabolites
fluxData <- fluxData[group != "blank", ]

# test simple healthy control vs. patient for summed reaction flux
testData <- fluxData[grep("EX_",rxn.clean)]
test <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 , formula = "flux ~ group + (1|PatientID)", splitBy = "rxn.clean")
test <- SummarizeStats(test, keep = "groupP")
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH")]
colnames(test)[colnames(test) == "group"] <- "rxn"
fwrite(test, file = file.path(res.dir, "Stats.HCvsP.csv.gz"))

# test healthy control vs. patient for summed reaction flux for specific time points
testData <- fluxData[tp2 !="" & grepl("EX_",rxn.clean),]
test <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 ,method = lm, formula = "flux ~ group", splitBy = c("rxn.clean", "tp2"))
test <- SummarizeStats(test, keep = c("groupP"))
test[,c("rxn","tp") := list(gsub("(.*)\\.(.*)","\\1",group),
                            gsub("(.*)\\.(.*)","\\2",group))]
testData <- fluxData[tp3!="" & grepl("EX_",rxn.clean),]
test2 <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 ,method = lm, formula = "flux ~ group", splitBy = c("rxn.clean", "tp3"))
test2 <- SummarizeStats(test2, keep = c("groupP"))
test2[,c("rxn","tp") := list(gsub("(.*)\\.(.*)","\\1",group),
                            gsub("(.*)\\.(.*)","\\2",group))]
test <- rbind(test,test2)
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH"), by = tp ]
#test[p.adj <0.05,]
#test[`Pr(>|t|)`<0.05,]
fwrite(test, file = file.path(res.dir, "Stats.HCvsP.TimeStratified.csv.gz"))

# test change in reactions which are specific to recovered patients 
testData <- fluxData[tp ==0 & grepl("EX_",rxn.clean) & Laxatives != "" & !is.na(BMISDS_KIGGS),]
test <- testStat2(data = testData[T8_status != "",],
                 method = lm,
                 formula1 = flux ~ BMISDS_KIGGS+Laxatives,
                 formula2 = residuals ~ T8_status,
                 splitBy = c("rxn.clean"))
test <- SummarizeStats(test, keep = c("T8_statusrelapsed"))
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH")]
colnames(test)[colnames(test) == "group"] <- "rxn"
#test[!is.na(`t value`)]
#test[`Pr(>|t|)`<0.05,]
fwrite(test, file = file.path(res.dir, "Stats.relapseTime0.csv.gz"))

# test for differences in the metabolic exchange of the microbes
fluxData <- fread(file.path(res.dir, "fluxDataRaw_01cutoff.csv.gz"))
# calculate the metabolic exchange between microbes
fluxData.innerExchange <- fluxData[grepl("^M[0-9]*_EX_",rxn), .(flux.abs = sum(abs(flux))), by = .(sample, rxn.clean)]
fluxData.outerExchange <- fluxData[Model_prefix == "EX", .(flux.outer=flux,rxn,sample)]
fluxData.exchange <- merge(fluxData.innerExchange, fluxData.outerExchange, by.x = c("sample","rxn.clean"), by.y = c("sample","rxn"), all.x = TRUE)
fluxData.exchange[is.na(flux.outer), flux.outer := 0]
fluxData.exchange[,flux.inner := (flux.abs - abs(flux.outer))/2]
fluxData.exchange[abs(flux.inner) <1e-6, flux.inner := 0]
fluxData.exchange <- merge(fluxData.exchange, meta, by.x = "sample", by.y = "external_name", all.x = TRUE)


# make the same stats as above
# test simple healthy control vs. patient for inner exchange flux
testData <- fluxData.exchange
test <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 , formula = "flux.inner ~ group + (1|PatientID)", splitBy = "rxn.clean")
test <- SummarizeStats(test, keep = "groupP")
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH")]
colnames(test)[colnames(test) == "group"] <- "rxn"
fwrite(test, file = file.path(res.dir, "StatsInnerExchange.HCvsP.csv.gz"))

# test healthy control vs. patient for inner exchange reaction flux for specific time points
testData <- fluxData.exchange[tp2!="",]
test <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 ,method = lm, formula = "flux.inner ~ group", splitBy = c("rxn.clean", "tp2"))
test <- SummarizeStats(test, keep = c("groupP"))
test[,c("rxn","tp") := list(gsub("(.*)\\.(.*)","\\1",group),
                            gsub("(.*)\\.(.*)","\\2",group))]
testData <- fluxData.exchange[tp3!="",]
test2 <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 ,method = lm, formula = "flux.inner ~ group", splitBy = c("rxn.clean", "tp3"))
test2 <- SummarizeStats(test2, keep = c("groupP"))
test2[,c("rxn","tp") := list(gsub("(.*)\\.(.*)","\\1",group),
                            gsub("(.*)\\.(.*)","\\2",group))]
test <- rbind(test,test2)
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH"), by = tp ]
#test[p.adj <0.05,]
#test[`Pr(>|t|)`<0.05,]
fwrite(test, file = file.path(res.dir, "StatsInnerExchange.HCvsP.TimeStratified.csv.gz"))

# test change in inner exchange reactions which are specific to recovered patients 
testData <- fluxData.exchange[tp ==0 & Laxatives != "" & !is.na(BMISDS_KIGGS),]
test <- testStat2(data = testData[T8_status != "",],
                 method = lm,
                 formula1 = flux.inner ~ BMISDS_KIGGS+Laxatives,
                 formula2 = residuals ~ T8_status,
                 splitBy = c("rxn.clean"))
test <- SummarizeStats(test, keep = c("T8_statusrelapsed"))
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH")]
colnames(test)[colnames(test) == "group"] <- "rxn"
#test[!is.na(`t value`)]
#test[`Pr(>|t|)`<0.05,]
fwrite(test, file = file.path(res.dir, "StatsInnerExchange.relapseTime0.csv.gz"))

# test for individual bacterial growth rate
testData <- fluxData[Model_prefix != "EX" & grepl("EX_cpd11416_c0", rxn),]
# add bin name to modeling data
abund <- fread(file.path(res.dir, "abundenceData_01cutoff.csv.gz"))
testData <- merge(testData, abund[,.(sample, Model_prefix = index, name)], by = c("sample","Model_prefix"), all.x = TRUE)
testData <- merge(testData, meta, by.x = "sample", by.y = "external_name")

# test for growth rate differences in indvidual microbes between HC and P
test <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 , formula = "flux ~ group + (1|PatientID)", splitBy = "name")
test <- SummarizeStats(test, keep = "groupP")
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH")]
#test[p.adj <0.05, ]
#test[`Pr(>|t|)`<0.05,]
colnames(test)[colnames(test) == "group"] <- "bin"
fwrite(test, file = file.path(res.dir, "StatsFluxGrowth.HCvsP.csv.gz"))

# test healthy control vs. patient for inner exchange reaction flux for specific time points
testData2 <- testData[tp2 !="",]
test <- testStat(data = testData2#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 ,method = lm, formula = "flux ~ group", splitBy = c("name", "tp2"))
test <- SummarizeStats(test, keep = c("groupP"))
test[,c("rxn","tp") := list(gsub("(.*)\\.(.*)$","\\1",group),
                            gsub("(.*)\\.(.*)$","\\2",group))]
testData2 <- testData[tp3 !="",]
test2 <- testStat(data = testData2#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 ,method = lm, formula = "flux ~ group", splitBy = c("name", "tp3"))
test2 <- SummarizeStats(test2, keep = c("groupP"))
test2[,c("rxn","tp") := list(gsub("(.*)\\.(.*)$","\\1",group),
                            gsub("(.*)\\.(.*)$","\\2",group))]
test <- rbind(test,test2)
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH"), by = tp ]
#test[p.adj <0.05,]
fwrite(test, file = file.path(res.dir, "StatsFluxGrowth.HCvsP.TimeStratified.csv.gz"))

# test change in reactions which are specific to recovered patients 
testData2 <- testData[tp ==0 & grepl("EX_",rxn.clean) & Laxatives != "" & !is.na(BMISDS_KIGGS),]
test <- testStat2(data = testData2[T8_status != "",],
                 method = lm,
                 formula1 = flux ~ BMISDS_KIGGS + Laxatives,
                 formula2 = residuals ~ T8_status,
                 splitBy = c("name"))
test <- SummarizeStats(test, keep = c("T8_statusrelapsed"))
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH")]
colnames(test)[colnames(test) == "group"] <- "rxn"
test[!is.na(`t value`)]
test[`Pr(>|t|)`<0.05,]
fwrite(test, file = file.path(res.dir, "StatsFluxGrowth.relapseTime0.csv.gz"))

# test for the PTR results
ptr <- fread(file.path(rsrc.dir, "poom_log2ptr.csv"))
ptr <- melt(ptr, id.var = "log2(PTR):genome_id/sample_id", value.name = "log2PTR",variable.name = "sample")
meta[,file_base := gsub("_PlusPFP_bracken","",file_name)]
ptr[,file_base := gsub("_R1_kneaddata_paired_unmapped_1","",sample)]
ptr <- merge(ptr, meta, by = "file_base", all.x = TRUE)

# test for growth rate differences in indvidual microbes between HC and P
testData <- ptr 
test <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 , formula = "log2PTR ~ group + (1|PatientID)", splitBy = "log2(PTR):genome_id/sample_id")
test <- SummarizeStats(test, keep = "groupP")
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH")]
colnames(test)[colnames(test) == "group"] <- "bin"
fwrite(test, file = file.path(res.dir, "StatsPTR.HCvsP.csv.gz"))

# test healthy control vs. patient for inner exchange reaction flux for specific time points
testData <- ptr[tp2 != "",]
test <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 ,method = lm, formula = "log2PTR ~ group", splitBy = c("log2(PTR):genome_id/sample_id", "tp2"))
test <- SummarizeStats(test, keep = c("groupP"))
test[,c("rxn","tp") := list(gsub("(.*)\\.(.*)$","\\1",group),
                            gsub("(.*)\\.(.*)$","\\2",group))]
testData <- ptr[tp3 != "",]
test2 <- testStat(data = testData#[rxn.clean %in% c("rxn00001_c0","rxn05012_c0"),]
                 ,method = lm, formula = "log2PTR ~ group", splitBy = c("log2(PTR):genome_id/sample_id", "tp3"))
test2 <- SummarizeStats(test2, keep = c("groupP"))
test2[,c("rxn","tp") := list(gsub("(.*)\\.(.*)$","\\1",group),
                            gsub("(.*)\\.(.*)$","\\2",group))]
test <- rbind(test,test2)
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH"), by = tp ]
test[p.adj <0.05,]
fwrite(test, file = file.path(res.dir, "StatsPTR.HCvsP.TimeStratified.csv.gz"))

# test change in inner exchange reactions which are specific to recovered patients 
testData <- ptr[tp == 0 & Laxatives != "" & !is.na(BMISDS_KIGGS) ,]
test <- testStat2(data = testData[T8_status != "",],
                 method = lm,
                 formula1 = "log2PTR ~ Laxatives + BMISDS_KIGGS",
                 formula2 = "residuals ~ T8_status",
                 splitBy = c("log2(PTR):genome_id/sample_id"))
test <- SummarizeStats(test, keep = c("T8_statusrelapsed"))
test[,p.adj := p.adjust(`Pr(>|t|)`, method = "BH")]
colnames(test)[colnames(test) == "group"] <- "bin"
#test[p.adj <0.05, ]
#test[`Pr(>|t|)`<0.05,]
fwrite(test, file = file.path(res.dir, "StatsPTR.relapseTime0.csv.gz"))

sessionInfo()
