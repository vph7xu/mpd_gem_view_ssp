#!/bin/bash
#SBATCH --job-name=gem_412
#SBATCH --partition=standard
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --output=/sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp/batch_logs/slurm_run412_%j.out
#SBATCH --account=phys_nrf

set -euo pipefail
cd /sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp
export OMP_NUM_THREADS=1
/sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp/bin/replay -c 0 -t 0 -z 1 -n -1 --tracking on --pedestal /sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp/database/gem_ped_472.dat --common_mode /sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp/database/CommonModeRange_472.txt /sfs/ceph/standard/sbs/CERN_BEAM_TEST/UVA_DATA_1/data_20Ar80CO2/20260723_DUT_uRWELL_hv_scan_GEM360/cern_beamtest_exp1_412.evio.0
python3 /sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp/analyze_all_runs.py --repo /sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp --collect-output 412 /sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp/run_calibrations_Muon_uRWELL_HVscan_ArCO2_tracking.csv
test -f /sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp/Rootfiles/run_calibrations_Muon_uRWELL_HVscan_ArCO2_tracking/cluster_0_cern_beamtest_exp1_412.root_data_quality_check.root
root -l -b -q 'scripts/plot_quality_results_detectors.cpp("/sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp/Rootfiles/run_calibrations_Muon_uRWELL_HVscan_ArCO2_tracking/cluster_0_cern_beamtest_exp1_412.root_data_quality_check.root","/sfs/ceph/standard/sbs/CERN_BEAM_TEST/mpd_gem_view_ssp_cern/mpd_gem_view_ssp/Rootfiles/run_calibrations_Muon_uRWELL_HVscan_ArCO2_tracking/cluster_0_cern_beamtest_exp1_412.root_data_quality_check_detectors.pdf",true,false,true)'
