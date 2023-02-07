#!/bin/bash
echo " ------------------------- "
date
hostname
pwd
whoami
echo " ------------------------- "

for YEAR in {2019..2022}
do

	for MON in {1..12}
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


