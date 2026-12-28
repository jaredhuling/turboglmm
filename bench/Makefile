# Reproduces the studies behind the vignette "Robustness, convergence, and accuracy" (vignettes/accuracy.Rmd.orig). See README.md.
#   make all OUT=new CORES=4     runs every study and writes the results to the folder new/
#   make search OUT=new          runs one study
#   make compare OUT=new         compares the results in new/ with those in results/
# Without OUT, the files in results/ are replaced, from which the vignette is compiled.
OUT ?= results
WORK ?= work
CORES ?= 4
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export VECLIB_MAXIMUM_THREADS = 1
R = Rscript
STUDIES = versions published profile separation laplace search links parts crossed tests robustness maxima curves forum

.PHONY: all messages compare vignette folders forum_data $(STUDIES)
all: $(STUDIES)

folders:
	mkdir -p $(OUT) $(WORK)/robustness $(WORK)/maxima $(WORK)/forum

versions: folders
	$(R) study/versions.R $(OUT)/accuracy_versions.csv
published: folders
	$(R) study/accuracy_bench.R published $(OUT)/accuracy_published.rds
profile: folders
	$(R) study/accuracy_profile.R $(OUT)/accuracy_profile.rds
separation: folders
	$(R) study/accuracy_separation.R 300 $(CORES) $(OUT)/accuracy_separation.rds
laplace: folders
	$(R) study/accuracy_laplace.R 500 $(CORES) $(OUT)/accuracy_laplace.rds
search: folders
	$(R) study/accuracy_search.R 30 $(CORES) $(OUT)/accuracy_search.rds 31000000
links: folders
	$(R) study/accuracy_links.R 50 $(CORES) $(OUT)/accuracy_links.rds 33000000
parts: folders
	$(R) study/accuracy_bench.R parts $(OUT)/accuracy_parts.rds 400 3400001 $(CORES)
crossed: folders
	$(R) study/accuracy_crossed.R 200 $(CORES) $(OUT)/accuracy_crossed.rds
tests: folders
	$(R) tests.R 1000 $(CORES) > $(OUT)/accuracy_tests.txt

# Data with little information: three packages in R, MixedModels.jl in Julia, and the exact likelihood
robustness: folders
	$(R) robustness.R 1000 3000001 $(CORES) $(WORK)/robustness
	julia --project=julia -e 'using Pkg; Pkg.instantiate()'
	julia --project=julia robustness.jl $(WORK)/robustness
	$(R) study/accuracy_robustness.R $(WORK)/robustness $(CORES)
	cp $(WORK)/robustness/accuracy_robustness.rds $(OUT)/
# Approximations with several maxima, in 4,000 other data sets
maxima: folders
	$(R) robustness.R 4000 200001 $(CORES) $(WORK)/maxima
	$(R) study/accuracy_maxima.R $(WORK)/maxima $(CORES) $(OUT)/accuracy_maxima.rds

# Questions from forums. The data are downloaded, because they are not part of this repository
forum_data: folders
	cd $(WORK)/forum && sh $(CURDIR)/study/forum/get.sh && python3 -I $(CURDIR)/study/forum/extract.py && $(R) $(CURDIR)/study/forum/load.R
forum: forum_data
	$(R) study/forum/offset.R $(WORK)/forum $(OUT)/accuracy_offset.rds
	$(R) study/forum/random_starts.R $(WORK)/forum $(CORES) $(OUT)/accuracy_random_starts.rds
	$(R) study/forum/starting_values.R $(WORK)/forum > $(OUT)/accuracy_starting_values.txt
	$(R) study/accuracy_forum.R $(WORK)/forum $(CORES) $(OUT)/accuracy_forum.rds

# Models with one curve for each group, whose likelihood can have two maxima
curves: folders
	$(R) study/accuracy_curves.R 200 $(CORES) $(OUT)/accuracy_curves.rds

# Messages about p-values: 300 designs with 2,000 data sets each. Not part of "all", because it requires about 11 hours of processor time
messages:
	cd .. && $(R) bench/study/reliability_run.R assessment 2000 $(CORES) 0
	cd .. && $(R) bench/study/reliability_evaluate.R bench/results/reliability assessment bench/$(OUT)/accuracy_messages.rds

compare:
	$(R) study/compare.R $(OUT)
vignette:
	cd .. && $(R) vignettes/_precompile.R accuracy
