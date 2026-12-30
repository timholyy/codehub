#!/bin/bash

mkdir $2
for i in `ls $1/`
  do
  mkdir $2/$i
  cp $1/$i/Images/per_base_quality.png $2/$i
  cp $1/$i/Images/per_base_sequence_content.png $2/$i
  cp $1/$i/Images/per_sequence_gc_content.png $2/$i
  cp $1/$i/Images/per_sequence_quality.png $2/$i
  done