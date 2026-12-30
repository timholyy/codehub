#!/bin/bash
if [ $3 ]
then
  queue=$3
else
  queue="psn"
fi
echo "queue: $queue"

bsub -J $1 -q $queue -n 8 -R "span[hosts=1]" -e %J.e -o %J.o "$2"
