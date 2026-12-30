protein=$1
name=$2
python2 /PERSONALBIO/work/genome/g01/database/Fungi/eggNOG/diamond_toKOG_db.py $protein $name
Rscript /PERSONALBIO/work/genome/g01/database/Fungi/eggNOG/KOG_plot2.R KOG_draw
