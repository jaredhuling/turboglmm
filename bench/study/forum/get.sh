# Downloads the 23 questions that are used in the accuracy vignette, and the data files to which eight of them link, into the
# current folder. extract.py then finds the data in the text of the questions, and load.R reads them and compares all files with
# checksums.csv, since the authors can change a question or a file.
mkdir -p csv q
api() { curl -s --compressed "https://api.stackexchange.com/2.3/questions/$2?site=$1&pagesize=100&filter=withbody" > "$1.json"; }
api stackoverflow "21344555;38997371;43033897;63332943;64114841;69947123;23478792;41521963;70773139;77354019;38357083;40965685;55594548;70687031"
api stats "311556;616155;169549;236518;306909;452807;159451;88960;521174"
get() { curl -sL --max-time 60 -o "csv/$1" "$2"; }
get CV311556.csv https://raw.githubusercontent.com/samuel-walker/glmm-help/master/LTDB_stackexchange.csv
get CV521174.csv https://raw.githubusercontent.com/marcoplebani85/datasets/master/unicorns.csv
get SO41521963.csv "https://www.dropbox.com/s/7vwhmiq452ml7ng/g.hab_for_stack.csv?dl=1"
get SO43033897.csv https://stats.idre.ucla.edu/stat/data/hdp.csv
get SO64114841.csv https://raw.githubusercontent.com/rnorouzian/e/master/nc.csv
get SO69947123.csv https://raw.githubusercontent.com/Leprechault/trash/main/my_glmm_dataset.csv
get CV616155.csv http://dnett.github.io/S510/RepeatedMeasures.txt
# This file contains the text of an R object instead of a table, so that load.R reads it
curl -sL --max-time 90 -o q/SO70773139_1.txt "https://drive.google.com/uc?export=download&id=11pvq-20O4d6z23pmnNuk8Hck2lwhamLS"
