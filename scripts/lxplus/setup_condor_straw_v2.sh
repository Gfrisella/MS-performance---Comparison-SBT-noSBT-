# Run on lxplus: ssh ... 'bash -s' < setup_condor_straw_v2.sh   (idempotent; submits both clusters)
set -e
export TMPDIR=/afs/cern.ch/work/g/gfrisell/straw_v2_test/tmp
B=/afs/cern.ch/work/g/gfrisell/condor_straw_v2
OUT=/eos/user/g/gfrisell/Muon_Shield_Analyzer/Output_data_condor
mkdir -p $B $TMPDIR
[ -s $B/files_noSBT.txt ] || cp /afs/cern.ch/work/g/gfrisell/condor_straw/files.txt $B/files_noSBT.txt
[ -s $B/files_SBT.txt ] || find /eos/user/g/gfrisell/MS/Simulation_Results/TRY_2026_EM_SST1_origin -name 'sim_*.root' | sort > $B/files_SBT.txt
wc -l $B/files_*.txt
for S in noSBT SBT; do
  [ $S = noSBT ] && A=Analysis_TRY_2026_EM_noSBT_full || A=Analysis_TRY_2026_EM_SST1_origin
  mkdir -p $B/$S/out $B/$S/err $B/$S/log $OUT/$A/straw_v2_parts
  cat > $B/$S/run.sh <<EOR
#!/bin/bash
export PATH=/cvmfs/ship-nightlies.cern.ch/pixi/0.72.0-rattlerfs-layers-d5a7568/bin:\$PATH
SCRATCH=\${_CONDOR_SCRATCH_DIR:-/tmp/\$USER/straw_\$\$}; export PIXI_CACHE_DIR=\$SCRATCH/pixi-cache TMPDIR=\$SCRATCH
export FILE_LIST=$B/files_$S.txt PART_DIR=$OUT/$A/straw_v2_parts
cd /eos/user/g/gfrisell/Muon_Shield_Analyzer
pixi run --frozen --manifest-path /afs/cern.ch/work/g/gfrisell/FairShip/pixi.toml python Straw_rate_DSST_v2.py chunk \$1 \$2
EOR
  chmod +x $B/$S/run.sh
  cat > $B/$S/straw.sub <<EOS
executable = $B/$S/run.sh
arguments = \$(Process) 100
output = $B/$S/out/\$(Process).out
error = $B/$S/err/\$(Process).err
log = $B/$S/log/straw.log
getenv = False
request_cpus = 1
request_memory = 3 GB
+JobFlavour = "longlunch"
queue 100
EOS
  cd $B/$S && condor_submit straw.sub
done
