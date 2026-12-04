#! /bin/sh
#
# Parameter sweep for the small 2D redissolution test.
#
# Run from anywhere:
#     sh simulation_setups/redissolution/2D/run_small.sh
#
# Results go to  <DATA_ROOT>/2D_test/100x200/small_<date_time>/<variant>/
# where DATA_ROOT defaults to a DATA folder next to the PNM code.
# Override the locations if needed:
#     DATA_ROOT=/scratch.global/$USER/DATA sh run_small.sh
#     KARST=/path/to/bin/karst             sh run_small.sh

# Folder of this script, and the top folder of the PNM code (3 levels up:
# simulation_setups/redissolution/2D -> repository root).
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
REPO_ROOT=$(cd "$SCRIPT_DIR/../../.." && pwd)

KARST=${KARST:-$REPO_ROOT/bin/karst}
DATA_ROOT=${DATA_ROOT:-$(dirname "$REPO_ROOT")/DATA}

if [ ! -x "$KARST" ]; then
  echo "karst executable not found: $KARST" >&2
  echo "Build it first, or run with  KARST=/path/to/bin/karst sh run_small.sh" >&2
  exit 1
fi
echo "karst : $KARST"
echo "data  : $DATA_ROOT"

CONFIG=$SCRIPT_DIR/config_small.txt
#CONFIG=$SCRIPT_DIR/config_radial.txt

RUN_DIR=$DATA_ROOT/2D_test/100x100
#RUN_DIR=$DATA_ROOT/2D_test/radial

printf "Preparing the simulation...\n\n"

mkdir -p "$RUN_DIR" || exit 1
cd "$RUN_DIR" || exit 1

# Creating proper directory
current_date_time=$(date +small_%Y_%m_%d_%H_%M_%S)

mkdir "$current_date_time"
if [ -d "$current_date_time" ]; then
  echo "Directory '$RUN_DIR/$current_date_time' created successfully."
else
  echo "Failed to create directory."
  exit 1
fi

cd "$current_date_time" || exit 1

cp "$CONFIG" ./config.txt || exit 1


printf "Running the simulation...\n\n"

dmin=0.001 # was 0.01 (the larger d_min the easier to get clog)
cut=true
los=107
d0=0.24

redissolution=true
if_randomness_in_regular_net=false
gauss_sigma_d=-0.5

for Da in 0.1 #0.1 0.5
do
for kappa2 in 0.1 1 10
do
for kappa in 0.1 10
do
  for gamma in 3
  do
  (
                param=Da-$Da-d0-$d0-gamma-$gamma-kappa-$kappa-cut_factor-$kappa2-dyn-1
                printf "Creating variant: %s\n" "$param"
                mkdir "$param"
                cd    "$param" || exit
                cp ../config.txt .

                {
                  echo gamma = $gamma
                   echo kappa = $kappa
                   echo kappa2 = $kappa2
                   echo Da    = $Da
                   echo d0    = $d0
                   echo d_min = $dmin
                   echo if_cut_d_min = $cut
                   echo random_seed = $los
                   echo if_redissolution = $redissolution
                   echo if_randomness_in_regular_net = $if_randomness_in_regular_net
                   echo gauss_sigma_d = $gauss_sigma_d

                } >> config.txt

                "$KARST" config.txt  >run_output.txt 2>run_errors.txt

             ) &   # each variant runs in parallel
done
done
done
done

# Keep the script alive until every run has finished.
# (Needed in a Slurm job: when the job script exits, its runs are killed.)
wait
printf "All runs finished: %s\n" "$RUN_DIR/$current_date_time"
