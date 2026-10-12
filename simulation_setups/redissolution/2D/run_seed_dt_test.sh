#! /bin/sh

# Multi-seed time-step test for redissolution (partial redissolution factor).
# Runs every seed at a coarse and a fine d_V_max, to compare the spread between seeds
# with the spread between time steps.
#
# Usage:  sh run_seed_dt_test.sh
#         OUT_DIR=/some/dir KARST=/path/to/karst sh run_seed_dt_test.sh

KARST=${KARST:-/Users/jingxuandeng/phd/KRG/research/diss_pre_ML/redissolution_mass_balance/bin/karst}
CONFIG=/Users/jingxuandeng/phd/KRG/research/diss_pre_ML/redissolution_mass_balance/simulation_setups/redissolution/2D/config_radial.txt
OUT_DIR=${OUT_DIR:-/Users/jingxuandeng/phd/KRG/research/diss_pre_ML/DATA/2D_test/radial/seed_dt_test/$(date +%Y_%m_%d)}

mkdir -p "$OUT_DIR" || exit 1
cd "$OUT_DIR" || exit 1
cp "$CONFIG" ./config.txt || exit 1
echo "Output in $OUT_DIR, binary $KARST"

Da=0.5
d0=0.1
gamma=1.05
kappa=1
kappa2=10

for seed in 20 21 22 23 24
do
for dVmax in 0.01 0.0025
do
  (
    dVmin=$(echo "$dVmax / 2" | bc -l)
    param=seed-$seed-dVmax-$dVmax
    printf "Creating variant: %s\n" "$param"
    mkdir -p "$param"
    cd "$param" || exit
    cp ../config.txt .
    {
      echo gamma = $gamma
      echo kappa = $kappa
      echo kappa2 = $kappa2
      echo Da = $Da
      echo d0 = $d0
      echo d_min_factor = 10
      echo if_cut_d_min = true
      echo random_seed = $seed
      echo if_redissolution = true
      echo if_randomness_in_regular_net = false
      echo gauss_sigma_d = -0.5
      echo if_save_vtk = false
      echo d_V_max = $dVmax
      echo d_V_min = $dVmin
    } >> config.txt
    "$KARST" config.txt > run_output.txt 2> run_errors.txt
  ) &
done
done
wait
echo "All runs finished."
