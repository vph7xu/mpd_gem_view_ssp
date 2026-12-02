#ifndef GENERATE_GEM_HISTOS_H
#define GENERATE_GEM_HISTOS_H

#include "histos.hpp"
#include "GEMSystem.h"
#include "GEMDetector.h"
#include "GEMPlane.h"
#include "TrackingDataHandler.h"
#include "VirtualDetector.h"
#include "tracking_struct.h"
#include "Tracking.h"
#include "MollerROStripDesign.hpp"
#include "log_tracks.hpp"
#include "Cuts.h"
#include <vector>
#include <utility>
#include <algorithm>
#include <TFile.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TMath.h>

#define WRITE_TRACKS_TO_DISK

namespace quality_check_histos
{
    inline double strip_sum_adc(const StripHit &hit){
      double sum = 0.;
      for (const auto adc : hit.ts_adc){
	      sum += adc;
      }
      return sum;
    }

    inline double cluster_sum_adc(const StripCluster &cluster){
      double sum = 0.;
      for (const auto &hit : cluster.hits){
	      //sum += strip_sum_adc(hit);
	      sum += hit.charge;
      }
      return sum;
    }


    // global variables
    static histos::HistoManager<> histM;
    static GEMSystem *gem_sys;
    static tracking_dev::TrackingDataHandler *tracking_data_handler;
    static tracking_dev::Tracking *tracking;
    static std::unordered_map<int, tracking_dev::VirtualDetector*> fDet;
    static std::string output_file_name;

    static int NDetector_Implemented = 0;

    // 
    void pass_handles(GEMSystem *sys, tracking_dev::TrackingDataHandler *handle);
    void set_output_name(std::string name);
    void fill_gem_histos(int event_number);
    void raw_histos(int event_number);
    void tracking_histos();
    void generate_tracking_based_2d_efficiency_plots();
    void save_histos();

    // helpers
    float get_strip_mean_time(const StripHit &h);
    float get_seed_strip_mean_time(const StripCluster &c);
    std::pair<double, double> convert_uv_to_xy_moller(const double &u, const double &v);
    std::pair<double, double> convert_xy_to_uv_moller(const double &x, const double &y);
    std::pair<double, double> convert_xw_to_xy_sbs(const double &x, const double &w);
    std::pair<double, double> convert_uv_to_xy_fit_cylindrical(const double &x, const double &w);
};

#endif



#ifdef GENERATE_GEM_HISTOS_CXX


////////////////////////////////////////////////////////////////////////////////
//                      data quality check histos                             //
////////////////////////////////////////////////////////////////////////////////


namespace quality_check_histos
{
    ///////////////////////////////////////////////////////////////////////////
    // setup
    ///////////////////////////////////////////////////////////////////////////

    void pass_handles(GEMSystem *sys, tracking_dev::TrackingDataHandler *handle)
    {
        gem_sys = sys;
        tracking_data_handler = handle;
        tracking = tracking_data_handler -> GetTrackingHandle();
        NDetector_Implemented = tracking_data_handler -> GetNumberofDetectors();
        fDet = tracking_data_handler -> GetDetectorList();

	std::cout << "\n========== Charge correlation cuts ==========\n";

	std::cout << "Config file: "<< Cuts::Instance().GetConfigPath()<< std::endl;

	for (int id = 0; id < 6; ++id) {
	    const double threshold = Cuts::Instance().ForModule("2d cluster adc assymetry", id).val<double>();

    	std::cout << "Module " << id<< " : charge asymmetry <= "<< threshold<< std::endl;
	}

	std::cout << "=============================================\n";


        histM.init();
#ifdef WRITE_TRACKS_TO_DISK
        log_tracks::open_tracks_text_file();
#endif
    }

    void set_output_name(std::string name)
    {
        output_file_name = name;
    }


    ///////////////////////////////////////////////////////////////////////////
    // entrance point
    ///////////////////////////////////////////////////////////////////////////

    void fill_gem_histos(int event_number)
    {
        raw_histos(event_number);
        tracking_histos();
    }


    ///////////////////////////////////////////////////////////////////////////
    // gem raw data histograms
    ///////////////////////////////////////////////////////////////////////////

    // data quality check ROOT histograms before tracking
    void raw_histos(int event_number)
    {
        // get all detectors
        if(!gem_sys) {
            std::cout<<"Null gem_sys"<<std::endl;
        }
        std::vector<GEMDetector*> detectors = gem_sys -> GetDetectorList();
        load_moller_strip_design_files();

        // event number
        histM.histo_1d<float>("h_event_number") -> Fill((float)event_number);

        // loop through all detectors
        for(auto &det: detectors)
        {
            int det_module_id = det -> GetDetID();
            GEMPlane *pln_x = det -> GetPlane(GEMPlane::Plane_X);
            GEMPlane *pln_y = det -> GetPlane(GEMPlane::Plane_Y);

            std::vector<StripCluster> x_clusters;
            std::vector<StripCluster> y_clusters;

            if(pln_x != nullptr) {
                double x_total_strips = pln_x -> GetCapacity() * 128;
                const std::vector<StripHit> &x_strip_hits = pln_x -> GetStripHits();
                int xs = static_cast<int>(x_strip_hits.size());

                // NOTE: X axis is det_module_id. Its range is fixed by
                // config/histo.conf; module_ids outside that range silently
                // land in the overflow bin. PRad-II uses 1..6 -- fine.
                histM.histo_2d<float>(Form("h_raw_fired_strip_plane%d", 0)) -> Fill(det_module_id, xs);
                histM.histo_2d<float>(Form("h_raw_occupancy_plane%d", 0)) -> Fill(
                        det_module_id, x_total_strips > 0 ? xs / x_total_strips : 0.);
                histM.histo_1d<float>(Form("h_raw_fired_strip_det%d_plane%d", det_module_id, 0)) -> Fill(xs);

                for(auto &i: x_strip_hits) {
                    histM.histo_1d<float>(Form("h_raw_xstrip_maxtimebin_layer%d", det_module_id)) -> Fill(i.max_timebin);
                    histM.histo_1d<float>(Form("h_raw_xstrip_adc_layer%d", det_module_id)) -> Fill(i.charge);
		    histM.histo_1d<float>(Form("h_raw_xstrip_sum_adc_layer%d", det_module_id))->Fill(strip_sum_adc(i));
                    histM.histo_1d<float>(Form("h_raw_strip_mean_time_x_layer%d", det_module_id)) -> Fill(get_strip_mean_time(i));
                    histM.histo_2d<float>(Form("h_raw_x_strip_adc_index_layer%d", det_module_id)) -> Fill(i.strip, i.charge);
                }

                x_clusters = pln_x -> GetStripClusters();

                if(x_clusters.size() > 0)
                    histM.histo_1d<float>(Form("h_raw_x_cluster_multiplicity_layer%d", det_module_id)) -> Fill(x_clusters.size());
            }
            else {
                histM.histo_2d<float>(Form("h_raw_fired_strip_plane%d", 0)) -> Fill(det_module_id, 0);
                histM.histo_2d<float>(Form("h_raw_occupancy_plane%d", 0)) -> Fill(det_module_id, 0);
                histM.histo_1d<float>(Form("h_raw_fired_strip_det%d_plane%d", det_module_id, 0)) -> Fill(0);
            }

            if(pln_y != nullptr) {
                double y_total_strips = pln_y -> GetCapacity() * 128;
                const std::vector<StripHit> &y_strip_hits = pln_y -> GetStripHits();
                int ys = static_cast<int>(y_strip_hits.size());

                histM.histo_2d<float>(Form("h_raw_fired_strip_plane%d", 1)) -> Fill(det_module_id, ys);
                histM.histo_2d<float>(Form("h_raw_occupancy_plane%d", 1)) -> Fill(
                        det_module_id, y_total_strips > 0 ? ys / y_total_strips : 0.);
                histM.histo_1d<float>(Form("h_raw_fired_strip_det%d_plane%d", det_module_id, 1)) -> Fill(ys);

                for(auto &i: y_strip_hits) {
                    histM.histo_1d<float>(Form("h_raw_ystrip_maxtimebin_layer%d", det_module_id)) -> Fill(i.max_timebin);
                    histM.histo_1d<float>(Form("h_raw_ystrip_adc_layer%d", det_module_id)) -> Fill(i.charge);
		    histM.histo_1d<float>(Form("h_raw_ystrip_sum_adc_layer%d", det_module_id)) -> Fill(strip_sum_adc(i));
                    histM.histo_1d<float>(Form("h_raw_strip_mean_time_y_layer%d", det_module_id)) -> Fill(get_strip_mean_time(i));
                    histM.histo_2d<float>(Form("h_raw_y_strip_adc_index_layer%d", det_module_id)) -> Fill(i.strip, i.charge);
                }

                y_clusters = pln_y -> GetStripClusters();

                if(y_clusters.size() > 0)
                    histM.histo_1d<float>(Form("h_raw_y_cluster_multiplicity_layer%d", det_module_id)) -> Fill(y_clusters.size());
            }
            else {
                histM.histo_2d<float>(Form("h_raw_fired_strip_plane%d", 1)) -> Fill(det_module_id, 0);
                histM.histo_2d<float>(Form("h_raw_occupancy_plane%d", 1)) -> Fill(det_module_id, 0);
                histM.histo_1d<float>(Form("h_raw_fired_strip_det%d_plane%d", det_module_id, 1)) -> Fill(0);
            }

            // ============================================================
            // X-Y charge-selected cluster pairing
            // ============================================================
            // This diagnostic deliberately uses the SAME charge-asymmetry
            // selection as the GEM clustering code. In matching mode 0,
            // rank-match clusters by peak ADC. In mode 1, try all X-Y pairs.
            // The latter is combinatorial, not a one-to-one assignment.
            std::sort(x_clusters.begin(), x_clusters.end(),
                      [](const StripCluster &a, const StripCluster &b) {
                          return a.peak_charge > b.peak_charge;
                      });
            std::sort(y_clusters.begin(), y_clusters.end(),
                      [](const StripCluster &a, const StripCluster &b) {
                          return a.peak_charge > b.peak_charge;
                      });

            // Mark each individual cluster once even if it is included in
            // several accepted pairs. The accepted-pair list separately
            // retains all valid combinations for the 2D histograms.
            std::vector<unsigned char> accepted_x(x_clusters.size(), 0);
            std::vector<unsigned char> accepted_y(y_clusters.size(), 0);
            std::vector<std::pair<size_t, size_t>> accepted_pairs;

            const int matching_mode =
                Cuts::Instance().__get("xy cluster matching mode").val<int>();

            // Try one candidate pair. Fill the uncut charge correlation even
            // when the pair fails, so the two histograms can be compared.
            auto consider_pair = [&](size_t ix, size_t iy)
            {
                const StripCluster &xc = x_clusters[ix];
                const StripCluster &yc = y_clusters[iy];

                // Sum of peak-strip ADC values; matches cluster_sum_adc()
                // used elsewhere in this file, not the waveform-time sum.
                const double qx = cluster_sum_adc(xc);
                const double qy = cluster_sum_adc(yc);

                histM.histo_2d<float>(
                    Form("h_raw_charge_correlation_layer%d", det_module_id)
                )->Fill(qx, qy);

                // Cuts.cpp currently tests xc.peak_charge vs yc.peak_charge.
                // Keep calling the centralized function so module-specific
                // overrides and future cut changes are respected.
                if (!Cuts::Instance().cluster_adc_assymetry(
                        xc, yc, det_module_id))
                    return;

                accepted_pairs.emplace_back(ix, iy);
                accepted_x[ix] = 1;
                accepted_y[iy] = 1;

                // Pair-based distributions. Each accepted pair contributes
                // one entry; unique-cluster 1D plots are filled later.
                histM.histo_2d<float>(
                    Form("h_raw_size_correlation_layer%d", det_module_id)
                )->Fill(xc.hits.size(), yc.hits.size());

                histM.histo_2d<float>(
                    Form("h_raw_seed_strip_mean_time_corr_layer%d", det_module_id)
                )->Fill(get_seed_strip_mean_time(xc),
                        get_seed_strip_mean_time(yc));

                if (det->GetType() == "MOLLERGEM") {
                    bool has_intersect = false;
                    for (const auto &xs : xc.hits) {
                        for (const auto &ys : yc.hits) {
                            if (has_intersect_bot_top(xs.strip, ys.strip)) {
                                has_intersect = true;
                                break;
                            }
                        }
                        if (has_intersect)
                            break;
                    }
                    if (has_intersect) {
                        const auto xy = convert_uv_to_xy_moller(
                            xc.position, yc.position);
                        histM.histo_2d<float>(
                            Form("h_raw_pos_correlation_layer%d", det_module_id)
                        )->Fill(xy.first, xy.second);
                    }
                }
                else if (det->GetType() == "FITCYLINDRICAL") {
                    const auto xy = convert_uv_to_xy_fit_cylindrical(
                        xc.position, yc.position);
                    histM.histo_2d<float>(
                        Form("h_raw_pos_correlation_layer%d", det_module_id)
                    )->Fill(xy.first, xy.second);
                }
                else if (det->GetType() == "INFNXWGEM" ||
                         det->GetType() == "UVAXWGEM") {
                    const auto xy = convert_xw_to_xy_sbs(
                        xc.position, yc.position);
                    histM.histo_2d<float>(
                        Form("h_raw_pos_correlation_layer%d", det_module_id)
                    )->Fill(xy.first, xy.second);
                }
                else {
                    histM.histo_2d<float>(
                        Form("h_raw_pos_correlation_layer%d", det_module_id)
                    )->Fill(xc.position, yc.position);
                }
            };

            // Set true to reproduce your earlier strongest-X/strongest-Y
            // charge-selection plots, independently of tracking mode.
            // The default false follows the configured matching mode.
            constexpr bool raw_histos_strongest_pair_only = true;

            if (raw_histos_strongest_pair_only) {
                if (!x_clusters.empty() && !y_clusters.empty())
                    consider_pair(0, 0);
            }
            else if (matching_mode == 0) {
                // Peak-charge-ranked one-to-one pairs.
                const size_t n = std::min(x_clusters.size(), y_clusters.size());
                for (size_t i = 0; i < n; ++i)
                    consider_pair(i, i);
            }
            else {
                // All combinations, matching GEMCluster mode 1.
                for (size_t ix = 0; ix < x_clusters.size(); ++ix) {
                    for (size_t iy = 0; iy < y_clusters.size(); ++iy)
                        consider_pair(ix, iy);
                }
            }

            // ============================================================
            // Correlation for accepted X-Y pairs
            // ============================================================
            for (const auto &pair : accepted_pairs) {
                const auto &xc = x_clusters[pair.first];
                const auto &yc = y_clusters[pair.second];

                histM.histo_2d<float>(
                    Form("h_raw_charge_correlation_cut_layer%d", det_module_id)
                )->Fill(cluster_sum_adc(xc), cluster_sum_adc(yc));

                // These legacy 'matched' histograms count PAIRS.
                // For unique cluster spectra, use *_chargecut_layerN below.
                histM.histo_1d<float>(
                    Form("h_matched_cluster_adc_x_layer%d", det_module_id)
                )->Fill(xc.peak_charge);
                histM.histo_1d<float>(
                    Form("h_matched_cluster_adc_y_layer%d", det_module_id)
                )->Fill(yc.peak_charge);
            }

            // Restrict to events with exactly ONE accepted pair.
            // This can be cleaner than the combinatorial distribution,
            // but it introduces a low-occupancy selection bias.
            if (accepted_pairs.size() == 1) {
                const auto &pair = accepted_pairs.front();
                const auto &xc = x_clusters[pair.first];
                const auto &yc = y_clusters[pair.second];
                histM.histo_2d<float>(
                    Form("h_raw_charge_correlation_unique_layer%d", det_module_id)
                )->Fill(cluster_sum_adc(xc), cluster_sum_adc(yc));
            }

            // Selected multiplicities: number of UNIQUE X/Y clusters that
            // appear in >=1 accepted X-Y pair (not number of pairs).
            // Fill once for every detector and event, including zero.
            const size_t n_x_selected = std::count(
                accepted_x.begin(), accepted_x.end(),
                static_cast<unsigned char>(1));
            const size_t n_y_selected = std::count(
                accepted_y.begin(), accepted_y.end(),
                static_cast<unsigned char>(1));

            histM.histo_1d<float>(
                Form("h_raw_x_cluster_multiplicity_chargecut_layer%d", det_module_id)
            )->Fill(n_x_selected);
            histM.histo_1d<float>(
                Form("h_raw_y_cluster_multiplicity_chargecut_layer%d", det_module_id)
            )->Fill(n_y_selected);

			// ============================================================
			// X-plane cluster histograms
			// ============================================================
			for (size_t ix = 0; ix < x_clusters.size(); ++ix){
			    const auto &cl = x_clusters[ix];
			 
			    // --------------------------------------------------------
			    // ORIGINAL HISTOGRAMS: no X-Y charge-correlation cut
			    // --------------------------------------------------------
			 
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_adc_x_layer%d", det_module_id)
			    )->Fill(cl.peak_charge);
			 
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_sum_adc_x_layer%d", det_module_id)
			    )->Fill(cluster_sum_adc(cl));
			 
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_size_x_layer%d", det_module_id)
			    )->Fill(cl.hits.size());
			 
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_pos_x_layer%d", det_module_id)
			    )->Fill(cl.position);
			 
			 
			    // --------------------------------------------------------
			    // CHARGE-SELECTED HISTOGRAMS
			    // --------------------------------------------------------
			 
			    if (!accepted_x[ix])
			        continue;
			 
			    // Cluster peak ADC
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_adc_x_chargecut_layer%d", det_module_id)
			    )->Fill(cl.peak_charge);
			 
			    // Cluster summed ADC
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_sum_adc_x_chargecut_layer%d", det_module_id)
			    )->Fill(cluster_sum_adc(cl));
			 
			    // Cluster size
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_size_x_chargecut_layer%d", det_module_id)
			    )->Fill(cl.hits.size());
			 
			    // Cluster position
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_pos_x_chargecut_layer%d", det_module_id)
			    )->Fill(cl.position);
			 
			 
			    // --------------------------------------------------------
			    // STRIPS BELONGING TO CHARGE-SELECTED CLUSTERS
			    // --------------------------------------------------------
			 
			    for (const auto &hit : cl.hits)
			    {
			        // Strip peak ADC
			        histM.histo_1d<float>(
			            Form("h_raw_xstrip_adc_chargecut_layer%d", det_module_id)
			        )->Fill(hit.charge);
			 
			        // Strip waveform sum ADC
			        histM.histo_1d<float>(
			            Form("h_raw_xstrip_sum_adc_chargecut_layer%d", det_module_id)
			        )->Fill(strip_sum_adc(hit));
			 
			        // Strip maximum time sample
			        histM.histo_1d<float>(
			            Form("h_raw_xstrip_maxtimebin_chargecut_layer%d", det_module_id)
			        )->Fill(hit.max_timebin);
			 
			        // Strip mean time
			        histM.histo_1d<float>(
			            Form("h_raw_strip_mean_time_x_chargecut_layer%d", det_module_id)
			        )->Fill(get_strip_mean_time(hit));
			 
			        // Strip ADC versus strip index
			        histM.histo_2d<float>(
			            Form("h_raw_x_strip_adc_index_chargecut_layer%d", det_module_id)
			        )->Fill(hit.strip, hit.charge);
			        		    }
			        		}
			 
			 
			    // ============================================================
			    // Y-plane cluster histograms
			    // ============================================================
			    for (size_t iy = 0; iy < y_clusters.size(); ++iy)
			    {
			    const auto &cl = y_clusters[iy];
			 
			    // --------------------------------------------------------
			    // ORIGINAL HISTOGRAMS: no X-Y charge-correlation cut
			    // --------------------------------------------------------
			 
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_adc_y_layer%d", det_module_id)
			    )->Fill(cl.peak_charge);
			 
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_sum_adc_y_layer%d", det_module_id)
			    )->Fill(cluster_sum_adc(cl));
			 
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_size_y_layer%d", det_module_id)
			    )->Fill(cl.hits.size());
			 
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_pos_y_layer%d", det_module_id)
			    )->Fill(cl.position);
			 
			 
			    // --------------------------------------------------------
			    // CHARGE-SELECTED HISTOGRAMS
			    // --------------------------------------------------------
			 
			    if (!accepted_y[iy])
			        continue;
			 
			    // Cluster peak ADC
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_adc_y_chargecut_layer%d", det_module_id)
			    )->Fill(cl.peak_charge);
			 
			    // Cluster summed ADC
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_sum_adc_y_chargecut_layer%d", det_module_id)
			    )->Fill(cluster_sum_adc(cl));
			 
			    // Cluster size
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_size_y_chargecut_layer%d", det_module_id)
			    )->Fill(cl.hits.size());
			 
			    // Cluster position
			    histM.histo_1d<float>(
			        Form("h_raw_cluster_pos_y_chargecut_layer%d", det_module_id)
			    )->Fill(cl.position);
			 
			 
			    // --------------------------------------------------------
			    // STRIPS BELONGING TO CHARGE-SELECTED CLUSTERS
			    // --------------------------------------------------------
			 
			    for (const auto &hit : cl.hits)
			    {
			        // Strip peak ADC
			        histM.histo_1d<float>(
			            Form("h_raw_ystrip_adc_chargecut_layer%d", det_module_id)
			        )->Fill(hit.charge);
			 
			        // Strip waveform sum ADC
			        histM.histo_1d<float>(
			            Form("h_raw_ystrip_sum_adc_chargecut_layer%d", det_module_id)
			        )->Fill(strip_sum_adc(hit));
			 
			        // Strip maximum time sample
			        histM.histo_1d<float>(
			            Form("h_raw_ystrip_maxtimebin_chargecut_layer%d", det_module_id)
			        )->Fill(hit.max_timebin);
			 
			        // Strip mean time
			        histM.histo_1d<float>(
			            Form("h_raw_strip_mean_time_y_chargecut_layer%d", det_module_id)
			        )->Fill(get_strip_mean_time(hit));
			 
			        // Strip ADC versus strip index
			        histM.histo_2d<float>(
			            Form("h_raw_y_strip_adc_index_chargecut_layer%d", det_module_id)
			        )->Fill(hit.strip, hit.charge);
    				}
			}
		}
	}


	///////////////////////////////////////////////////////////////////////////
	// tracking based histograms
	///////////////////////////////////////////////////////////////////////////

	// data quality check ROOT histograms with tracking
	void tracking_histos()
	{
		double xt, yt, xp, yp, chi2ndf;
		bool found_track = tracking -> GetBestTrack(xt, yt, xp, yp, chi2ndf);

		tracking_dev::point_t pt(xt, yt, 0);
		tracking_dev::point_t dir(xp, yp, 1.);

		if(!found_track) {
			histM.histo_1d<float>("h_ntracks_found") -> Fill(0);
			//histM.histo_1d<float>("h_nhits_on_best_track") -> Fill(0);
			return;
		}
        for(auto &it: fDet) {
            const tracking_dev::point_t & origin = it.second -> GetOrigin();
            const tracking_dev::point_t & dimension = it.second -> GetDimension();
			tracking_dev::point_t projected_hit = tracking->GetTrackingUtility() -> projected_point(pt, dir, it.second->GetZPosition());

            // fitted hit must fall within the detector acceptance
            if(projected_hit.x < (origin.x - dimension.x/2) || projected_hit.x > (origin.x + dimension.x/2))
                return;

            if(projected_hit.y < (origin.y - dimension.y/2) || projected_hit.y > (origin.y + dimension.y/2))
                return;
        }

		histM.histo_1d<float>("h_ntracks_found") -> Fill(tracking -> GetNGoodTrackCandidates());
		histM.histo_1d<float>("h_nhits_on_best_track") -> Fill(tracking -> GetNHitsonBestTrack());

		// fill best track to histograms
		histM.histo_1d<float>("h_xtrack") -> Fill(xt);
		histM.histo_1d<float>("h_ytrack") -> Fill(yt);
		histM.histo_1d<float>("h_xptrack") -> Fill(xp);
		histM.histo_1d<float>("h_yptrack") -> Fill(yp);
		histM.histo_1d<float>("h_chi2ndf") -> Fill(chi2ndf);

		// part 1)
		// get inclusive residue
        const std::vector<tracking_dev::point_t>& hits_on_best_track = tracking -> GetVHitsOnBestTrack();

#ifdef WRITE_TRACKS_TO_DISK
        log_tracks::append_track(hits_on_best_track);
#endif

		for(auto &it: hits_on_best_track)
		{
			int module_id = it.module_id;

			histM.histo_1d<float>(Form("h_max_timebin_x_plane_gem%d", module_id)) -> Fill(it.x_max_timebin);
			histM.histo_1d<float>(Form("h_max_timebin_y_plane_gem%d", module_id)) -> Fill(it.y_max_timebin);
			histM.histo_1d<float>(Form("h_cluster_size_x_plane_gem%d", module_id)) -> Fill(it.x_size);
			histM.histo_1d<float>(Form("h_cluster_size_y_plane_gem%d", module_id)) -> Fill(it.y_size);
			histM.histo_1d<float>(Form("h_cluster_adc_x_plane_gem%d", module_id)) -> Fill(it.x_peak);
			histM.histo_1d<float>(Form("h_cluster_adc_y_plane_gem%d", module_id)) -> Fill(it.y_peak);
		}

		int n_good_track_candidates = tracking -> GetNGoodTrackCandidates();

		if(n_good_track_candidates > 0)
			histM.histo_1d<float>("h_ntrack_candidates") -> Fill(n_good_track_candidates);

		for(auto &it: fDet)
		{
            int det_module_id = it.second -> GetDetModuleID();

            tracking_dev::point_t hit_did_hit;
            bool fired = false;
            for(auto &i: hits_on_best_track) {
                if(i.module_id == det_module_id) {
                    fired = true;
                    hit_did_hit = i;
                }
            }

			tracking_dev::point_t hit_should_hit = tracking->GetTrackingUtility() -> projected_point(pt, dir, it.second->GetZPosition());
 
			if(fired)
			{
				histM.histo_1d<float>(Form("h_xresid_gem%d_inclusive", det_module_id)) -> Fill(hit_did_hit.x - hit_should_hit.x);
				histM.histo_1d<float>(Form("h_yresid_gem%d_inclusive", det_module_id)) -> Fill(hit_did_hit.y - hit_should_hit.y);

				histM.histo_2d<float>(Form("h_didhit_xy_gem%d", det_module_id)) -> Fill(hit_did_hit.x, hit_did_hit.y);
				histM.histo_1d<float>(Form("h_didhit_x_gem%d", det_module_id)) -> Fill(hit_did_hit.x);
				histM.histo_1d<float>(Form("h_didhit_y_gem%d", det_module_id)) -> Fill(hit_did_hit.y);
			}

            histM.histo_2d<float>(Form("h_shouldhit_xy_gem%d", det_module_id)) -> Fill(hit_should_hit.x, hit_should_hit.y);
		}

        // fill did_hit and should_hit 2D histograms -- for tracking based efficiency study
		for(auto &it: fDet)
		{
            int det_module_id = it.second -> GetDetModuleID();

            // a valid track should have at least 3 hits
            if(hits_on_best_track.size() < 3)
                continue;
 
            bool det_fired = false;
            for(auto &i: hits_on_best_track) {
                if( i.module_id == det_module_id)
                    det_fired = true;
            }
            // if the track has only 3 hits, and this detector is one of them, then we cannot use this track for efficiency calculation
            if(det_fired && hits_on_best_track.size() == 3)
                continue;
 
            tracking_dev::point_t hit_did_hit;
            bool fired = false;
            for(auto &i: hits_on_best_track) {
                if(i.module_id == det_module_id) {
                    fired = true;
                    hit_did_hit = i;
                }
            }

			tracking_dev::point_t hit_should_hit = tracking->GetTrackingUtility() -> projected_point(pt, dir, it.second->GetZPosition());
 
			if(fired)
			{
				histM.histo_2d<float>(Form("h_for_efficiency_didhit_xy_gem%d", det_module_id)) -> Fill(hit_did_hit.x, hit_did_hit.y);
			}

            histM.histo_2d<float>(Form("h_for_efficiency_shouldhit_xy_gem%d", det_module_id)) -> Fill(hit_should_hit.x, hit_should_hit.y);
		}

		// part 2)
		// get exclusive residue plots
		size_t n_total_hits_on_best_track = hits_on_best_track.size();
		// exclusive fitting must has minimum 4 (3 without current layer)
		if( ((int)n_total_hits_on_best_track - 1 ) >= 3) 
		{
			for(size_t _ihit = 0; _ihit<hits_on_best_track.size(); _ihit++)
			{
				std::vector<tracking_dev::point_t> temp;
				for(size_t ihit = 0; ihit < hits_on_best_track.size(); ihit++) {
					if(ihit != _ihit)
						temp.push_back(hits_on_best_track[ihit]);
				}

				// do a fit excluding the hit on the current layer
				double xtrack, ytrack, xptrack, yptrack, chi2ndf;
				std::vector<double> xresid, yresid;
				tracking -> GetTrackingUtility() -> FitLine(temp, xtrack, ytrack, xptrack, yptrack, chi2ndf, 
						xresid, yresid);

				// project to the current detector
				int _module_id = hits_on_best_track[_ihit].module_id;
				tracking_dev::point_t _pt(xtrack, ytrack, 0);
				tracking_dev::point_t _dir(xptrack, yptrack, 1.);
				tracking_dev::point_t _p = tracking->GetTrackingUtility() -> projected_point(_pt, _dir, fDet[_module_id]->GetZPosition());

				// get exclusive residue
				double x_exclusive_d = _p.x - hits_on_best_track[_ihit].x;
				double y_exclusive_d = _p.y - hits_on_best_track[_ihit].y;
				histM.histo_1d<float>(Form("h_xresid_gem%d_exclusive", _module_id)) -> Fill(x_exclusive_d);
				histM.histo_1d<float>(Form("h_yresid_gem%d_exclusive", _module_id)) -> Fill(y_exclusive_d);

				// get residue vs x/y position 2d plots
				histM.histo_2d<float>(Form("h_xresid_x_did_hit_gem%d_exclusive", _module_id)) -> Fill(hits_on_best_track[_ihit].x, x_exclusive_d);
				histM.histo_2d<float>(Form("h_xresid_y_did_hit_gem%d_exclusive", _module_id)) -> Fill(hits_on_best_track[_ihit].y, x_exclusive_d);
				histM.histo_2d<float>(Form("h_xresid_x_should_hit_gem%d_exclusive", _module_id)) -> Fill(_p.x, x_exclusive_d);
				histM.histo_2d<float>(Form("h_xresid_y_should_hit_gem%d_exclusive", _module_id)) -> Fill(_p.y, x_exclusive_d);
				histM.histo_2d<float>(Form("h_yresid_x_did_hit_gem%d_exclusive", _module_id)) -> Fill(hits_on_best_track[_ihit].x, y_exclusive_d);
				histM.histo_2d<float>(Form("h_yresid_y_did_hit_gem%d_exclusive", _module_id)) -> Fill(hits_on_best_track[_ihit].y, y_exclusive_d);
				histM.histo_2d<float>(Form("h_yresid_x_should_hit_gem%d_exclusive", _module_id)) -> Fill(_p.x, y_exclusive_d);
				histM.histo_2d<float>(Form("h_yresid_y_should_hit_gem%d_exclusive", _module_id)) -> Fill(_p.y, y_exclusive_d);
			}
		}

        // part 3)
        // get tracker-only based residue plots (in case you have non-tracker and tracker chambers)
        // ---- tracks are fitted using trackers only
        // ---- use the best track, project to non-tracker chambers, and find the residues,
        // ---- we will use the closest detected 2D hits on non-tracker chambers
        // ---- we will search thechamber for the closest hit
        // ---- search radius around the projected hit is configurable
        //
        // if you don't separate chambers into trackers and non-trackers,
        // then these plots will be equivalent to inclusive residue plots
        if(found_track) {
            for(auto &det: fDet) {
                // look for the closest 2d hit
                float search_radius = Cuts::Instance().__get("effective search radius").val<float>();
                size_t total_2d_hits = det.second -> Get2DHitCounts();

                // since each 2D hit might have different z position due to rotation
                // so we have to do the projection point by point
                double r = 99999999;
                double xresidue = r, yresidue = r, x_did_hit = r, y_did_hit = r;

                for(size_t i=0; i<total_2d_hits; i++) {
                    tracking_dev::point_t p_i  = det.second -> Get2DHit(i);
                    tracking_dev::point_t p = tracking->GetTrackingUtility() -> projected_point(pt, dir, p_i.z);
                    tracking_dev::point_t p_diff = p_i - p;

                    double distance = p_diff.mod();

                    // only search within the search_radius
                    if(distance > search_radius)
                        continue;

                    if(distance < r) {
                        r = distance;
                        xresidue = p_diff.x;
                        yresidue = p_diff.y;
                        x_did_hit = p_i.x;
                        y_did_hit = p_i.y;
                    }
                }

                int _module_id = det.second -> GetDetModuleID();
                GEMDetector *_gem_det = gem_sys -> GetDetector(_module_id);

                // 1d should hit -tracker based histograms
                double z_gem = det.second -> GetOrigin().z;
                tracking_dev::point_t p = tracking->GetTrackingUtility() -> projected_point(pt, dir, z_gem);

                double should_hit_x = p.x, should_hit_y = p.y;

                // 1d should hit is for 1D efficiency study, the XY coord should be converted back to UV plane for all UV chambers
                if(_gem_det && (_gem_det -> GetType() == "MOLLERGEM") )
                {
                    std::pair<double, double> uv = convert_xy_to_uv_moller(p.x, p.y);
                    should_hit_x = uv.first, should_hit_y = uv.second;
                }
                // this is for 1D efficiency study, XY should be converted to UV
                histM.histo_1d<float>(Form("h_xshould_hit_tracker_based_gem%d", _module_id)) -> Fill(should_hit_x);
                histM.histo_1d<float>(Form("h_yshould_hit_tracker_based_gem%d", _module_id)) -> Fill(should_hit_y);

                // 2d should hit - tracker based histograms, (for 2D, it should still use XY)
                histM.histo_2d<float>(Form("h_xyshould_hit_tracker_based_gem%d", _module_id)) -> Fill(p.x, p.y);

                // fill residue plots -- these should be from using 2D matched hits
                if( r < 99999999 )
                {
                    histM.histo_1d<float>(Form("h_xresidue_gem%d_tracker_exclusive", _module_id)) -> Fill(xresidue);
                    histM.histo_1d<float>(Form("h_yresidue_gem%d_tracker_exclusive", _module_id)) -> Fill(yresidue);

                    histM.histo_2d<float>(Form("h_xresidue_x_did_hit_gem%d_tracker_exclusive", _module_id)) -> Fill(x_did_hit, xresidue);
                    histM.histo_2d<float>(Form("h_xresidue_y_did_hit_gem%d_tracker_exclusive", _module_id)) -> Fill(y_did_hit, xresidue);
                    histM.histo_2d<float>(Form("h_yresidue_x_did_hit_gem%d_tracker_exclusive", _module_id)) -> Fill(x_did_hit, yresidue);
                    histM.histo_2d<float>(Form("h_yresidue_y_did_hit_gem%d_tracker_exclusive", _module_id)) -> Fill(y_did_hit, yresidue);

                    // 2D did hit
                    histM.histo_2d<float>(Form("h_xydid_hit_tracker_based_gem%d", _module_id)) -> Fill(x_did_hit, y_did_hit);
                }

                // fill 1d did hits -- for 1D efficiency study, these should be from plane clusters, not from 2D matched hits
                //  -- so redo search using 1D hits
                auto find_best_1d_hit = [&](const std::vector<tracking_dev::point_t> &plane_hits, bool use_x) -> double
                {
                    double best_coord = 99999999;
                    double best_r = 99999999;

                    for(const auto &i: plane_hits) {
                        tracking_dev::point_t p = tracking->GetTrackingUtility() -> projected_point(pt, dir, i.z);

                        double projected_coord;
                        if( _gem_det && (_gem_det -> GetType() == "MOLLERGEM") ) {
                            // moller case
                            std::pair<double, double> uv = convert_xy_to_uv_moller(p.x, p.y);
                            projected_coord = use_x? uv.first : uv.second;
                        } else {
                            projected_coord = use_x? p.x : p.y;
                        }

                        double diff = use_x? std::abs(i.x - projected_coord) : std::abs(i.y - projected_coord);

                        // only search within the search_radius
                        if(diff > search_radius)
                            continue;

                        if(diff < best_r) {
                            best_r = diff;
                            best_coord = use_x ? i.x : i.y;
                        }
                    }

                    return best_coord;
                };
                
                double x_did_hit_1d = find_best_1d_hit(det.second->Get1DHits(0), true);
                double y_did_hit_1d = find_best_1d_hit(det.second->Get1DHits(1), false);

                // 1d did hit -tracker based histograms
                if(x_did_hit_1d != 99999999)
                    histM.histo_1d<float>(Form("h_xdid_hit_tracker_based_gem%d", _module_id)) -> Fill(x_did_hit_1d);
                if(y_did_hit_1d != 99999999)
                    histM.histo_1d<float>(Form("h_ydid_hit_tracker_based_gem%d", _module_id)) -> Fill(y_did_hit_1d);
            }
        }
    }

    void generate_tracking_based_2d_efficiency_plots()
    {
        // generate gem tracking based efficiency plots

        const std::vector<int> &det_module_ids = tracking_data_handler -> GetDetectorModuleIDs();
        for(auto &i: det_module_ids) {
            int NXBINS_did_hit = histM.histo_2d<float>((Form("h_didhit_xy_gem%d", i)))->GetNbinsX();
            int NXBINS_should_hit = histM.histo_2d<float>((Form("h_shouldhit_xy_gem%d", i)))->GetNbinsX();
            if(NXBINS_did_hit != NXBINS_should_hit) {
                std::cout<<"The X Bins for did_hit histos should be the same with should_hit histos, checking config file histo.conf"<<std::endl;
                exit(0);
            }
            int NYBINS_did_hit = histM.histo_2d<float>((Form("h_didhit_xy_gem%d", i)))->GetNbinsY();
            int NYBINS_should_hit = histM.histo_2d<float>((Form("h_shouldhit_xy_gem%d", i)))->GetNbinsY();
            if(NYBINS_did_hit != NYBINS_should_hit) {
                std::cout<<"The Y Bins for did_hit histos should be the same with should_hit histos, checking config file histo.conf"<<std::endl;
                exit(0);
            }

            for(int xbins = 1; xbins < NXBINS_did_hit; xbins++)
            {
                for(int ybins = 1; ybins < NYBINS_did_hit; ybins++) {
                    float did = histM.histo_2d<float>((Form("h_didhit_xy_gem%d", i))) -> GetBinContent(xbins, ybins);
                    float should = histM.histo_2d<float>((Form("h_shouldhit_xy_gem%d", i))) -> GetBinContent(xbins, ybins);

                    float eff = 0;
                    if(should >0) eff = (did / should < 1) ? did / should : 1.;
                    histM.histo_2d<float>(Form("h_2defficiency_xy_gem%d", i)) -> SetBinContent(xbins, ybins, eff);
                }
            }
        }
    }


    ///////////////////////////////////////////////////////////////////////////
    // write histograms to disks
    ///////////////////////////////////////////////////////////////////////////

    void save_histos()
    {
        std::string path = output_file_name + std::string("_data_quality_check.root");
        std::cout<<"Writing data quality check histograms to : "<<path<<std::endl;
        histM.save(path.c_str());
    }

    ///////////////////////////////////////////////////////////////////////////
    // helpers
    ///////////////////////////////////////////////////////////////////////////

    float get_strip_mean_time(const StripHit& s){
        int ts = (int)s.ts_adc.size();
        float adc = 0;
        float time_adc = 0;
        for(int i=0; i<ts; i++) {
            adc += s.ts_adc[i];
            time_adc += s.ts_adc[i] * 25. * (i+1);
        }
        if(adc > 0)
            return time_adc / adc;
        return 0;
    };

    float get_seed_strip_mean_time(const StripCluster &c){
        float res = -1;
        float adc = -9999999;
        for(auto &i: c.hits) {
            float tmp = get_strip_mean_time(i);
            if(i.charge > adc) {
                adc = i.charge;
                res = tmp;
            }
        }
        return res;
    };

    std::pair<double, double> convert_uv_to_xy_moller(const double &_u, const double &_v)
    {
        // moller strip angle is 26.5 degree
        double angle = 26.5 * 3.1415926 / 180.;
        double u = _u, v = _v;

        // this is for the first 2 prototype chambers, not for MOLLER production chambers
        ////u += 20;
        //v -= 406 * TMath::Sin(angle / 2.);
        //double y = -0.5 * ( (u-v) / TMath::Tan(angle/2.) - 406);
        //double x = 0.5 * ( u + v);

        // this is for Moller production chambers
        double y = -0.5 * (u-v)/TMath::Sin(angle/2.);
        double x =  0.5 * (u+v)/TMath::Cos(angle/2.);

        return std::make_pair(x, y);
    }

    std::pair<double, double> convert_xy_to_uv_moller(const double &_x, const double &_y)
    {
        // convert xy to UV coords, this is only for 1D plane efficiency study, as you
        // can't convert a single U or V coordinate to X or Y coordinate
        double angle = 26.5 * 3.1415926 / 180.;
        double x = _x, y = _y;

        double u = x * TMath::Cos(angle/2.) - y * TMath::Sin(angle/2.);
        double v = x * TMath::Cos(angle/2.) + y * TMath::Sin(angle/2.);

        return std::make_pair(u, v);
    }

    std::pair<double, double> convert_xw_to_xy_sbs(const double &_x, const double &_w)
    {
        // SBS W strip angle is 45 degree
        //double angle = 45 * 3.1415926 / 180.;
        double x = _x, w = _w;

        double y = w / TMath::Sqrt(2);

        return std::make_pair(x, y);
    }

    std::pair<double, double> convert_uv_to_xy_fit_cylindrical(const double &u, const double &v)
    {
        //return std::make_pair(u, v);

        // FIT Cylindircal strip angle is 45 degree, for both U and V strips
        double angle = 45 * 3.1415926 / 180.;
        double x = 0, y = 0; 

        x = TMath::Cos(angle) * u - TMath::Sin(angle) * v;
        y = TMath::Sin(angle) * u + TMath::Cos(angle) * v;

        return std::make_pair(x, y);
    }

}

#endif
