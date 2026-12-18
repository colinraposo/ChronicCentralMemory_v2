library(ArchR)
addArchRThreads(threads = 22) 
addArchRGenome("mm10")
require(BSgenome.Mmusculus.UCSC.mm10)
proj <- loadArchRProject("~/Experiments/CR41_ChronicAndAcuteMemory_scATACseq/analysis_d160TetPos/ArchR_Output_Directory")
proj <- addGroupCoverages(ArchRProj = proj, groupBy = "Clusters",force=TRUE)
proj <- addReproduciblePeakSet(ArchRProj = proj, groupBy = "Clusters", force=TRUE, pathToMacs2 = "/home/colin/.local/bin/macs2") 
proj <- addPeakMatrix(ArchRProj = proj,force=TRUE)

saveArchRProject(proj)

