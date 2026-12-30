#!/bin/bash

de_mirna=`less $1|sed '1d'|cut -f 1|sort -u|wc -l`
de_mirna_target=`less $1|sed '1d'|cut -f 2|sort -u|wc -l`
target_number=`less $1|sed '1d'|wc -l`

echo -e $de_mirna"\t"$de_mirna_target"\t"$target_number > $2/target_summary