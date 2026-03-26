# Porthmeus
# 25.05.07
print(date())
require(data.table)
require(ggplot2)

rsrc.dir <- file.path("..","resources", "simulationresult_01cutoff")
res.dir <- file.path("..","results")


# combine data to one file
fluxFiles <- list.files(rsrc.dir, pattern = "fluxes.csv.gz")
fluxData <- lapply(file.path(rsrc.dir,fluxFiles), fread)
names(fluxData) <- gsub("(.*)\\.22.*$", "\\1",fluxFiles)
fluxData <- lapply(names(fluxData), function(x) cbind(sample = x, fluxData[[x]]))
fluxData <- do.call(rbind, fluxData)
names(fluxData)[2] <- "rxn"
# add clean reaction names
fluxData[, rxn.clean := gsub("^M[0-9]*_", "", rxn)]
# remove low flux values
fluxData <- fluxData[abs(flux) >1e-6,]
# write the data
fwrite(fluxData, file = file.path(res.dir, "fluxDataRaw_01cutoff.csv.gz"))

# summarize fluxes per reaction and sample, add 0 flux for missing reactions
fluxDataSum <- fluxData[Model_prefix != "EX",.(flux = sum(flux)), by =.(rxn.clean, sample)]
fluxData_mat <- dcast(data = fluxDataSum, rxn.clean ~ sample,
                      value.var = "flux", fill = 0)
fluxDataSum <- melt(fluxData_mat, id.var = "rxn.clean", value.name = "flux", variable.name = "sample")
fluxDataSum[abs(flux)<1e-6, flux := 0]
# write the data
fwrite(fluxDataSum, file = file.path(res.dir, "fluxDataSum_01cutoff.csv.gz"))


# adjust metadata
meta <- fread(file.path(rsrc.dir, "..", "rosetta_stone_w_clinical.csv"))
# add the relapse status to earlier timepoints
relapsed <- unique(meta[T8_status != "",.(PatientID, T8_status)])
meta <- meta[,T8_status:= NULL]
meta <- merge(meta, relapsed, by="PatientID", all.x = TRUE)
# add timepoints in proper format
meta[group != "blank", tp := as.integer(gsub("[K|P][0-9]*_T([0-9]).*", "\\1",external_name))]
# create an extra variable for HC1 vs. T0, HC1 vs. T7 and HC2 vs. T8
conv <- data.frame(time = c("HC1","T0","HC2","T8"), gr = c("HC1_vs_T0","HC1_vs_T0","HC2_vs_T8","HC2_vs_T8"))
rownames(conv) <- conv[["time"]]
x <- meta[,time]
meta[,tp2 := conv[x,"gr"]]
conv <- data.frame(time = c("HC1","T7"), gr = c("HC1_vs_T7","HC1_vs_T7"))
rownames(conv) <- conv[["time"]]
meta[,tp3 := conv[x,"gr"]]
# write data
fwrite(meta, file = file.path(res.dir, "rosetta_stone_w_clinical.csv"))

# combine the abundence data
abFiles <- list.files(rsrc.dir, pattern = "community.csv")
abData <- lapply(file.path(rsrc.dir,abFiles), fread)
names(abData) <- gsub("(.*)\\.22.*$", "\\1",abFiles)
abData <- lapply(names(abData), function(x) cbind(sample = x, abData[[x]]))
abData <- do.call(rbind, abData)
# TODO combine with taxonomic mapping
# write the data
fwrite(abData, file = file.path(res.dir, "abundenceData_01cutoff.csv.gz"))

print(sessionInfo())
