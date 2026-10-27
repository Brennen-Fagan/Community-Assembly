

directory <- '.'
librarypath <- file.path(directory, "Rlibs")
if (!dir.exists(librarypath)) {
  dir.create(librarypath, showWarnings = FALSE)
}
.libPaths(c(librarypath, .libPaths()))

allLibraryPaths <- .libPaths()

source(file.path(directory, "TimeSpaceAndTimeSeries-10-Dictionaries.R"))
source(file.path(directory, "TimeSpaceAndTimeSeries-10b-SimulationFunction.R"))

library(parallel)
library(doParallel)
library(foreach)
library(iterators)

cores <- 10

logisticCarryingCapacity <-
  NULL # OR
# list(Basal = 1000) # 300 or 3000 also have arguments.

characteristicRateOverride <-
  NULL # OR
# 0.02887 # median from 10f-Eigenvalues

parameterChoices <- data.frame(
  pp = 142486, # as in main
  ppSeed = 1101:1300, # 200 replicates
  dyn = 4929, # as in main
  dynSeed = 1101:1300, # 200 replicates,
  events = 26, # descreased number of events, controls length of simulation
  eventsSeed = 1101:1300, # 200 replicates,
  initconds = 1, # as in main
  initcondsSeed = 1101:1300, # 200 replicates,
  dispersal = NA, # as in main
  distance = 5, # base effect of 5
  saff = 7, # uniformly at random preferences
  saffSeed = 1101:1300, # 200 replicates,
  paff = 3, # patch of type 0.5
  paffSeed = 1101:1300 # 200 replicates,
)

parameterChoices <- parameterChoices %>% dplyr::select(
  dplyr::starts_with("pp"),
  dplyr::starts_with("dyn"),
  dplyr::starts_with("events"),
  dplyr::starts_with("initconds"),
  dplyr::starts_with("dispersal"),
  dplyr::starts_with("distance"),
  dplyr::starts_with("saff"),
  dplyr::starts_with("paff"),
  dplyr::everything()
) %>% dplyr::arrange(
  dplyr::across(dplyr::everything())
)

# Going to try to get clever to spread out the pool generation.
parameterChoices <- parameterChoices %>% dplyr::mutate(
  firsts = !duplicated(interaction(ppSeed, dynSeed))
) %>% dplyr::group_by(
  firsts
) %>% dplyr::mutate(
  priority = ifelse(
    # If you're a first, increase priority so that there are two runs
    # between all cores and each new pool creation roughly.
    firsts, (dplyr::row_number() - 1) * cores * 2, dplyr::row_number()
  )
) %>% dplyr::arrange(
  priority
)

if (cores > 1) {
  clust <- parallel::makeCluster(min(nrow(parameterChoices), cores),
                                 outfile = "")
  doParallel::registerDoParallel(clust)
  `%op%` <- foreach::`%dopar%`
} else {
  `%op%` <- foreach::`%do%`
}
toExport <- unlist(lapply(
  1:8, # Non-seed columns of parameterChoices
  function(id, pcs, dicts) {
    indices <- unique(unlist(pcs[, id]))
    dictChoices <- dicts[[id]][indices, ]
    stringCols <- unlist(lapply(dictChoices,
                                function(x) all(is.character(x))))
    dictChoices[, stringCols] %>% unlist()
  },
  pcs = parameterChoices %>% dplyr::select(-dplyr::ends_with("Seed")),
  dicts = list(poolpatchDictionaryOrigin, dynamicsDictionaryOrigin,
               eventsDictionaryOrigin, initialConditionsDictionaryOrigin,
               dispersalDictionaryOrigin, distanceDictionaryOrigin,
               speciesAffinityDictionaryOrigin, patchAffinityDictionaryOrigin)
)) %>% unique()

toExport <- toExport[!grepl("=", toExport, fixed = TRUE) &
                       !grepl("::", toExport, fixed = TRUE) &
                       !is.na(toExport) ]
toExport <- toExport[toExport %in% ls()]

abundanceSamples <- foreach::foreach(
  pc = iterators::iter(parameterChoices, by = "row"),
  .export = toExport
) %op% {
  .libPaths(allLibraryPaths)
  # print(dir(allLibraryPaths))
  library(RMTRCode2); library(dplyr); library(foreach)

  pc <- unlist(pc) # untibble so we are passing numerics.
  print(pc)
  retval <- simulationWrapper(
    poolpatchDictionaryChoice = pc[1],
    poolpatchSeedChoice = pc[2],
    dynamicsDictionaryChoice = pc[3],
    dynamicsSeedChoice = pc[4],
    eventsDictionaryChoice = pc[5],
    eventsSeedChoice = pc[6],
    initialConditionsDictionaryChoice = pc[7],
    initialConditionsSeedChoice = pc[8],
    dispersalDictionaryChoice = pc[9],
    distanceDictionaryChoice = pc[10],
    speciesAffinityDictionaryChoice = pc[11],
    speciesAffinitySeedChoice = pc[12],
    patchAffinityDictionaryChoice = pc[13],
    patchAffinitySeedChoice = pc[14],
    logisticCarryingCapacity = logisticCarryingCapacity,
    characteristicRateOverride = force(characteristicRateOverride),
    loadPoolPatchDynamicsIfAble = FALSE, # One-off runs.
    returnResults = TRUE,
    saveResults = FALSE,
    skipIfSaveExists = FALSE
  )
  # Retrieve just the abundances, make sure to remove time column.
  totalAbundance <- retval$Abundance[nrow(retval$Abundance), -1] |> sum()

  print(paste(paste(pc, collapse = " "), "done"))
  return(totalAbundance)
}

if (cores > 1)
  parallel::stopCluster(clust)

abundanceSamples <- unlist(abundanceSamples)
hist(abundanceSamples[1:100]/abundanceSamples[101:200] - 1, breaks = 20)
hist(outer(abundanceSamples, abundanceSamples, FUN = function(x, y) x/y - 1),
     breaks = 100)
