#!/bin/bash
# snapshot every run folder and write the summary table
cd ~/ADEPT2_st
: > snap_status.txt
./snapshot.sh off   ~/ADEPT2_an/off     16248459 >> snap_status.txt 2>&1
./snapshot.sh def   ~/ADEPT2_fin/def    16248474 >> snap_status.txt 2>&1
./snapshot.sh defq  ~/ADEPT2_fin/defq   16248475 >> snap_status.txt 2>&1
./snapshot.sh def2  ~/ADEPT2_fin2/def2  16248520 >> snap_status.txt 2>&1
./snapshot.sh def3  ~/ADEPT2_fin3/def3  16248526 >> snap_status.txt 2>&1
./snapshot.sh all3  ~/ADEPT2_fin3/all3  16248527 >> snap_status.txt 2>&1
./snapshot.sh defq3 ~/ADEPT2_fin3/defq3 16248528 >> snap_status.txt 2>&1
./snapshot.sh def4  ~/ADEPT2_fin4/def4  16248823 >> snap_status.txt 2>&1
./snapshot.sh all4  ~/ADEPT2_fin4/all4  16248824 >> snap_status.txt 2>&1
./snapshot.sh defq4 ~/ADEPT2_fin4/defq4 16248825 >> snap_status.txt 2>&1
SQ=/ospool/ap40/data/tengfei.luo/containers/adept-v4.sqsh
apptainer exec $SQ bash -c "source /opt/conda/etc/profile.d/conda.sh && conda activate polymer-workflow && ADEPT_STRUCTURE_STRICT=0 python collect_structure.py stage_topo structure_control_summary.csv off=snap/off:off def=snap/def defq=snap/defq def2=snap/def2 def3=snap/def3 all3=snap/all3:all defq3=snap/defq3 def4=snap/def4 all4=snap/all4:all defq4=snap/defq4" 2>&1 | grep -v "^\[STRUCT\]" | tail -30
python3 structure_tables.py structure_control_summary.csv ~/ADEPT2_st/build_test_key.csv > structure_control_tables.md 2>&1
