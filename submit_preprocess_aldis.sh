#!/bin/bash
echo " ------------------------- "
date
hostname
pwd
whoami
echo " ------------------------- "

for YEAR in {2018..2021}
do

	for MON in {4..9}
	do
		sbatch preprocess_aldis.R --year $YEAR --month $MON
	done
done

echo " ------------------------- "
date
hostname
pwd
whoami
echo " ------------------------- "


