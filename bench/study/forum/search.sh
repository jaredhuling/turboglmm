# Questions about convergence on Stack Overflow and Cross Validated: the 40 with the most votes for each of six
# searches on each site, run on December 27, 2026. Writes one JSON file per search into the current folder.
# The order of the results depends on the votes and changes over time. The questions that were used are therefore retrieved by
# their numbers in get.sh, and this script only documents how they were found.
for s in stackoverflow stats; do
  for t in "glmer+convergence" "glmer+failed+to+converge" "pwrssUpdate" "Model+failed+to+converge+with+max+grad" "glmmTMB+non-positive-definite+Hessian" "PIRLS+step-halvings"; do
    curl -s --compressed "https://api.stackexchange.com/2.3/search/advanced?order=desc&sort=votes&q=$t&site=$s&pagesize=40&filter=withbody" > "$(echo "$s-$t" | tr '+' '_').json"; sleep 1
  done
done
