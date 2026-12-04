// Extended detector quality report for mpd_gem_view_ssp (CERN configuration).
// Derived from scripts/plot_quality_results_detectors.cpp, repository GPL-3.0.
// ROOT: .L plot_quality_results_detectors.cpp+
// plot_quality_results_detectors("quality.root", "quality.pdf");
// Input: *_data_quality_check.root. No replay changes; input opened READ.
#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TColor.h>
#include <TSystem.h>
#include <TROOT.h>
#include <TString.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TLegend.h>
#include <TBox.h>
#include <TLine.h>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace detector_quality {
const char* detectorNames[6] = {
    "GEM-#muRWELL tracker (layer 0)", "GEM (layer 1)",
    "DUT (layer 2)", "DUT (layer 3)",
    "GEM-#muRWELL tracker (layer 4)", "GEM-#muRWELL tracker (layer 5)"};
const bool isTracker[6] = {true,true,false,false,true,true}; // gem_tracking_cern.conf
const double positionHalfRange[6] = {60,60,190,190,60,60};
const double peakAdcMax=2100, clusterSizeMax=9.5, stripSumMax=4000, clusterSumMax=5000;
const int timeSamples=9;
const char* pairSelection="X/Y pairs selected during replay";
const char* cutLabel="";
// Display-only settings: use saved axis ranges for tracking plots.
struct Panel {
    std::string key,title,x,y; double lo,hi,ylo,yhi;
    Panel(std::string k,std::string t,std::string a="",double l=0,double h=0,
          std::string b="Entries",double yl=0,double yh=0)
      :key(k),title(t),x(a),y(b),lo(l),hi(h),ylo(yl),yhi(yh){}
};
std::string key(const char* pattern,int d){ return Form(pattern,d); }
void note(double x,double y,const char* s,double size=0.035){
    TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(size); t.DrawLatex(x,y,s);
}
TH1* get(TFile& f,const std::string& k){TH1* h=nullptr; f.GetObject(k.c_str(),h);return h;}
void styleAxis(TAxis* a){a->SetLabelFont(42);a->SetTitleFont(42);a->SetLabelSize(.045);a->SetTitleSize(.052);a->SetNdivisions(505);}
void styleHist(TH1* h){
    h->SetStats(false);h->SetTitle("");
    for(auto* a:{h->GetXaxis(),h->GetYaxis(),h->GetZaxis()})styleAxis(a);
    h->GetXaxis()->SetTitleOffset(1.15);h->GetYaxis()->SetTitleOffset(1.25);
}
void setupPad(TPad* p,bool two=false){
    p->SetFillColor(kWhite);p->SetFrameFillColor(kWhite);p->SetLeftMargin(.15);
    p->SetRightMargin(two?.19:.06);p->SetBottomMargin(.18);p->SetTopMargin(.16);p->SetTicks(1,1);
}
void header(TCanvas& c,TFile& f,const char* title,const char* section,int pageNo){
    c.Clear(); c.cd(); note(.04,.966,title,.032);note(.04,.931,section,.022);
    note(.04,.027,gSystem->BaseName(f.GetName()),.012);note(.93,.027,Form("%d",pageNo),.016);
    if(*cutLabel)note(.04,.902,cutLabel,.017);
}
void print(TCanvas& c,const char* pdf){c.Modified();c.Update();c.Print(pdf);}
void missing(const std::string& s){note(.13,.54,"Histogram not available",.045);note(.08,.42,s.c_str(),.025);std::cerr<<"Missing: "<<s<<'\n';}
void drawHist(TFile& f,const Panel& p,int n,int pageNo,bool log1,bool log2,
              std::vector<std::unique_ptr<TH1>>& copies){
    auto* pad=static_cast<TPad*>(gPad);setupPad(pad);
    TH1* original=get(f,p.key);
    if(!original || original->GetDimension()>2){note(.15,.91,p.title.c_str(),.05);missing(p.key);return;}
    copies.emplace_back(static_cast<TH1*>(original->Clone(Form("dq_%d_%d",pageNo,n))));
    TH1* h=copies.back().get();h->SetDirectory(nullptr);styleHist(h);
    if(!p.x.empty())h->GetXaxis()->SetTitle(p.x.c_str());
    if(!p.y.empty())h->GetYaxis()->SetTitle(p.y.c_str());
    if(p.hi>p.lo)h->GetXaxis()->SetRangeUser(p.lo,p.hi);
    if(h->GetDimension()==1 && (p.key.find("h_raw_xstrip_sum_adc_layer")==0 || p.key.find("h_raw_ystrip_sum_adc_layer")==0)){
        int first=std::max(1,h->GetXaxis()->GetFirst()),last=std::min(h->GetNbinsX()-1,h->GetXaxis()->GetLast());
        if(first<=last)h->GetXaxis()->SetRange(first,last);
    }
    if(h->GetDimension()==2){
        pad->SetRightMargin(.19);if(p.yhi>p.ylo)h->GetYaxis()->SetRangeUser(p.ylo,p.yhi);
        pad->SetLogz(log2 && h->GetMaximum()>0);if(log2 && h->GetMaximum()>0)h->SetMinimum(.5);
        h->Draw("COLZ");
    }else{
        h->SetLineColor(TColor::GetColor(n%2?"#D55E00":"#0072B2"));h->SetLineWidth(2);h->SetFillStyle(0);
        pad->SetLogy(log1 && h->GetMaximum()>0);h->SetMinimum(log1 && h->GetMaximum()>0?.5:0.);
        h->Draw("HIST");
    }
    note(.15,.91,p.title.c_str(),.05);if(h->GetEntries()==0)note(.25,.55,"No entries",.045);
}
void page(TCanvas& c,TFile& f,const char* pdf,int d,const char* section,
          const std::vector<Panel>& panels,int pageNo,bool log1,bool log2){
    header(c,f,d<0?"Tracking system":detectorNames[d],section,pageNo);
    TPad body("dq_body","",.01,.05,.99,.89);body.Draw();body.Divide(2,3,.007,.012);
    std::vector<std::unique_ptr<TH1>> copies;
    for(size_t i=0;i<panels.size();++i){body.cd(i+1);drawHist(f,panels[i],i,pageNo,log1,log2,copies);}
    print(c,pdf);body.Clear();c.cd();
}

// Counts include under/overflow for integrated efficiencies; no display cuts.
// In this replay each did/should map is filled at most once per selected event.
// Spatial maps use MEASURED numerator coordinates and PREDICTED denominator
// coordinates; hence they are occupancy ratios, not exact local efficiencies.
struct Pair {std::string name,num,den;};
Pair matchXY(int d){return {"XY matched",key("h_xydid_hit_tracker_based_gem%d",d),key("h_xyshould_hit_tracker_based_gem%d",d)};}
Pair matchX(int d){return {"X/U matched",key("h_xdid_hit_tracker_based_gem%d",d),key("h_xshould_hit_tracker_based_gem%d",d)};}
Pair matchY(int d){return {"Y/V matched",key("h_ydid_hit_tracker_based_gem%d",d),key("h_yshould_hit_tracker_based_gem%d",d)};}
Pair otherHits(int d){return {"Track-hit fraction (>=3 other hits)",key("h_for_efficiency_didhit_xy_gem%d",d),key("h_for_efficiency_shouldhit_xy_gem%d",d)};}
Pair bestHits(int d){return {"Best-track participation",key("h_didhit_xy_gem%d",d),key("h_shouldhit_xy_gem%d",d)};}
struct Counts {double n=0,d=0,eff=0,lo=0,hi=0;bool valid=false,available=false;};
double total(const TH1* h){
    if(!h)return 0;
    if(h->GetDimension()==1)return h->Integral(0,h->GetNbinsX()+1);
    if(h->GetDimension()==2){auto* t=static_cast<const TH2*>(h);return t->Integral(0,t->GetNbinsX()+1,0,t->GetNbinsY()+1);}
    return 0;
}
Counts count(TFile& f,const Pair& p){
    Counts r;auto* n=get(f,p.num);auto* d=get(f,p.den);
    if(!n||!d||n->GetDimension()!=d->GetDimension()||n->GetDimension()>2)return r;
    r.available=true;r.n=total(n);r.d=total(d);
    // Count histograms are unweighted in this replay. Wilson interval (z=1).
    if(r.d<=0||r.n<0||r.n>r.d||std::abs(r.n-std::round(r.n))>1e-6||std::abs(r.d-std::round(r.d))>1e-6)return r;
    r.valid=true;r.eff=r.n/r.d;double a=1+1/r.d;
    double mid=(r.eff+.5/r.d)/a,half=std::sqrt(r.eff*(1-r.eff)/r.d+.25/(r.d*r.d))/a;
    r.lo=std::max(0.,mid-half);r.hi=std::min(1.,mid+half);return r;
}
std::string label(const Counts& r){
    if(!r.available)return "N/A (missing)";
    if(!r.valid){if(r.d==0)return "N/A (zero trials)";return Form("INVALID (%.0f/%.0f)",r.n,r.d);}
    return Form("%.2f%% (%.0f/%.0f)",100*r.eff,r.n,r.d);
}
bool sameAxis(const TAxis* a,const TAxis* b){
    if(a->GetNbins()!=b->GetNbins())return false;
    for(int i=1;i<=a->GetNbins()+1;++i){double x=a->GetBinLowEdge(i),y=b->GetBinLowEdge(i);if(std::abs(x-y)>1e-9*std::max(1.,std::max(std::abs(x),std::abs(y))))return false;}
    return true;
}
bool compatible(TH1* n,TH1* d,int dim){return n&&d&&n->GetDimension()==dim&&d->GetDimension()==dim&&sameAxis(n->GetXaxis(),d->GetXaxis())&&(dim==1||sameAxis(n->GetYaxis(),d->GetYaxis()));}
void ratioError(const Pair& p){note(.10,.55,"Missing or incompatible count histograms",.037);note(.06,.42,p.num.c_str(),.023);note(.06,.35,p.den.c_str(),.023);std::cerr<<"Cannot form ratio: "<<p.num<<" / "<<p.den<<'\n';}
void ratio2D(TFile& f,const Pair& p,int minTrials){
    setupPad(static_cast<TPad*>(gPad),true);
    TH1* n=get(f,p.num);TH1* d=get(f,p.den);
    if(!compatible(n,d,2)){ratioError(p);return;}
    auto* m=static_cast<TH2*>(d->Clone(Form("dq_ratio2_%s",p.den.c_str())));m->SetDirectory(nullptr);m->Reset("ICES");
    styleHist(m);m->GetXaxis()->SetTitle("X [mm]");m->GetYaxis()->SetTitle("Y [mm]");m->GetZaxis()->SetTitle("Measured / projected counts");
    double maxRatio=1.;int above=0,used=0;
    for(int x=1;x<=m->GetNbinsX();++x)for(int y=1;y<=m->GetNbinsY();++y){
        const double a=n->GetBinContent(x,y),b=d->GetBinContent(x,y);
        if(b<minTrials||a<0)continue;
        const double q=a/b;m->SetBinContent(x,y,q);maxRatio=std::max(maxRatio,q);++used;if(q>1.+1e-9)++above;
    }
    m->SetMinimum(-.000001);m->SetMaximum(maxRatio);m->DrawCopy("COLZ");
    // Gray runs mask low/no denominator bins; genuine 0 stays visible.
    TBox box;box.SetFillColor(kGray);box.SetLineColor(kGray);
    for(int y=1;y<=m->GetNbinsY();++y){
        int start=0;
        for(int x=1;x<=m->GetNbinsX()+1;++x){
            bool mask=x<=m->GetNbinsX()&&(d->GetBinContent(x,y)<minTrials||n->GetBinContent(x,y)<0);
            if(mask && !start)start=x;
            if(!mask && start){box.DrawBox(m->GetXaxis()->GetBinLowEdge(start),m->GetYaxis()->GetBinLowEdge(y),m->GetXaxis()->GetBinUpEdge(x-1),m->GetYaxis()->GetBinUpEdge(y));start=0;}
        }
    }
    gPad->RedrawAxis();
    note(.15,.94,(p.name+" spatial ratio").c_str(),.043);
    note(.15,.875,Form("Gray: trials < %d; bins > 1: %d",minTrials,above),.035);
    if(!used)note(.21,.52,"No populated denominator bins",.043);
    if(above)std::cerr<<p.name<<" "<<p.den<<": "<<above<<" spatial bins above 1 (not clipped)\n";
    delete m;
}
void ratio1D(TFile& f,const Pair& p,int minTrials){
    setupPad(static_cast<TPad*>(gPad));TH1* n=get(f,p.num);TH1* d=get(f,p.den);
    if(!compatible(n,d,1)){ratioError(p);return;}
    TGraph gr;double ymax=1.;int above=0;
    for(int i=1;i<=d->GetNbinsX();++i){double a=n->GetBinContent(i),b=d->GetBinContent(i);if(b<minTrials||a<0)continue;double q=a/b;gr.SetPoint(gr.GetN(),d->GetXaxis()->GetBinCenter(i),q);ymax=std::max(ymax,q);if(q>1.+1e-9)++above;}
    auto* frame=gPad->DrawFrame(d->GetXaxis()->GetXmin(),0,d->GetXaxis()->GetXmax(),1.12*ymax);
    styleHist(frame);frame->GetXaxis()->SetTitle(p.name.find("X/U")==0?"X/U [mm]":"Y/V [mm]");frame->GetYaxis()->SetTitle("Measured / projected counts");
    TLine line;line.SetLineStyle(2);line.DrawLine(d->GetXaxis()->GetXmin(),1,d->GetXaxis()->GetXmax(),1);
    gr.SetMarkerStyle(20);gr.SetMarkerSize(.65);gr.SetMarkerColor(kBlue+1);if(gr.GetN())gr.DrawClone("P SAME");
    note(.15,.94,(p.name+" spatial ratio").c_str(),.048);note(.15,.875,Form("Trials >= %d; bins > 1: %d",minTrials,above),.035);
    if(!gr.GetN())note(.22,.52,"No populated denominator bins",.043);
}
void efficiencyPage(TCanvas& c,TFile& f,const char* pdf,int d,int pageNo,bool log2,int minTrials){
    header(c,f,detectorNames[d],isTracker[d]?"Matched-hit diagnostics (biased for reference layers)":"DUT matching to reference tracks",pageNo);
    TPad body("dq_eff_body","",.01,.05,.99,.89);body.Draw();body.Divide(2,3,.007,.012);
    std::vector<std::unique_ptr<TH1>> copies;Pair xy=matchXY(d),x=matchX(d),y=matchY(d);
    body.cd(1);drawHist(f,{xy.den,"Projected reference tracks","X [mm]",0,0,"Y [mm]"},0,pageNo,false,log2,copies);
    body.cd(2);drawHist(f,{xy.num,"Matched measured 2D hits","X [mm]",0,0,"Y [mm]"},1,pageNo,false,log2,copies);
    body.cd(3);ratio2D(f,xy,minTrials);
    body.cd(4);setupPad(static_cast<TPad*>(gPad));note(.08,.91,"Integrated matched-hit fractions",.051);
    note(.08,.73,("X/U: "+label(count(f,x))).c_str(),.042);note(.08,.59,("Y/V: "+label(count(f,y))).c_str(),.042);note(.08,.45,("XY: "+label(count(f,xy))).c_str(),.042);
    note(.08,.28,"Spatial ratios use measured vs projected bins.",.034);note(.08,.20,"Values above 1 are possible from migration.",.034);
    if(isTracker[d])note(.08,.10,"Reference hit can enter track fit: biased.",.034);
    body.cd(5);ratio1D(f,x,minTrials);body.cd(6);ratio1D(f,y,minTrials);
    print(c,pdf);body.Clear();c.cd();
}
void trackerPage(TCanvas& c,TFile& f,const char* pdf,int d,int pageNo,bool log2,int minTrials){
    header(c,f,detectorNames[d],"Best-track hit fractions: diagnostic, not an independent efficiency",pageNo);
    TPad body("dq_trk_body","",.01,.05,.99,.89);body.Draw();body.Divide(2,3,.007,.012);
    std::vector<std::unique_ptr<TH1>> copies;Pair p=otherHits(d),q=bestHits(d);
    body.cd(1);drawHist(f,{p.den,"Projected: >=3 other hits","X [mm]",0,0,"Y [mm]"},0,pageNo,false,log2,copies);
    body.cd(2);drawHist(f,{p.num,"On-track hit: >=3 other hits","X [mm]",0,0,"Y [mm]"},1,pageNo,false,log2,copies);
    body.cd(3);ratio2D(f,p,minTrials);body.cd(4);setupPad(static_cast<TPad*>(gPad));
    note(.08,.87,"Track-hit fractions",.055);note(.08,.68,label(count(f,p)).c_str(),.046);note(.08,.52,"All accepted best tracks:",.042);note(.08,.40,label(count(f,q)).c_str(),.046);note(.08,.23,"No leave-one-out refit in efficiency fills.",.033);
    body.cd(5);drawHist(f,{q.den,"All best-track projections","X [mm]",0,0,"Y [mm]"},4,pageNo,false,log2,copies);
    body.cd(6);ratio2D(f,q,minTrials);
    print(c,pdf);body.Clear();c.cd();
}
void summary(TCanvas& c,TFile& f,const char* pdf,int pageNo,std::ofstream& csv,long long totalTriggers){
    header(c,f,"Tracking and detector efficiency summary","Integrated count ratios, including underflow and overflow",pageNo);
    note(.05,.865,"Layer / role",.024);note(.23,.865,"X/U matched",.024);note(.45,.865,"Y/V matched",.024);note(.67,.865,"XY matched",.024);
    for(int d=0;d<6;++d){
        double yy=.825-.046*d;note(.05,yy,Form("%d / %s",d,isTracker[d]?"Tracker":"DUT"),.021);
        Counts x=count(f,matchX(d)),y=count(f,matchY(d)),xy=count(f,matchXY(d));
        note(.23,yy,label(x).c_str(),.019);note(.45,yy,label(y).c_str(),.019);note(.67,yy,label(xy).c_str(),.019);
        for(const Pair& p:{matchX(d),matchY(d),matchXY(d),otherHits(d),bestHits(d)}){
            Counts r=count(f,p);if(csv){csv<<d<<','<<(isTracker[d]?"tracker":"DUT")<<','<<p.name<<','<<p.num<<','<<p.den<<',';
            if(r.available)csv<<r.n<<','<<r.d<<',';else csv<<",,";
            if(r.valid)csv<<100*r.eff<<','<<100*r.lo<<','<<100*r.hi;else csv<<",,";
            csv<<','<<(r.valid?"ok":(!r.available?"missing":(r.d==0?"zero_trials":"invalid_counts")))<<'\n';}
        }
    }
    note(.05,.525,"DUT XY matched = matched 2D hits / accepted reference projections.",.022);
    note(.05,.492,"Reference-layer matched fractions are biased if the layer enters the track fit.",.021);
    note(.05,.46,"Track-hit fractions for reference layers (>=3 other hits):",.023);
    for(int d=0,k=0;d<6;++d)if(isTracker[d]){note(.05+(k%2)*.48,.421-(k/2)*.042,Form("L%d: %s",d,label(count(f,otherHits(d))).c_str()),.022);++k;}
    auto* h=get(f,"h_ntracks_found");
    if(h&&h->GetDimension()==1){
        int zero=h->GetXaxis()->FindFixBin(0.);double all=total(h),positive=0;
        // The multiplicity histogram contains 0 or positive integer candidates.
        if(zero>=1&&zero<=h->GetNbinsX())positive=h->Integral(zero+1,h->GetNbinsX()+1);
        note(.05,.30,Form("Events with accepted tracks: %.0f; entries in multiplicity histogram: %.0f",positive,all),.022);
        if(totalTriggers>0&&positive<=totalTriggers&&totalTriggers>=all)note(.05,.258,Form("Accepted-track / supplied triggers: %.2f%% (%.0f/%lld)",100*positive/totalTriggers,positive,totalTriggers),.023);
        else if(totalTriggers>0)note(.05,.258,"Supplied trigger count inconsistent with multiplicity counts.",.022);
        else note(.05,.258,"Full trigger denominator not supplied; system efficiency not quoted.",.022);
        note(.05,.22,"Replay omits found tracks outside common acceptance from multiplicity entries.",.020);
    }else note(.05,.30,"Tracking multiplicity not available.",.024);
    note(.05,.15,"CSV includes 68.3% approximate Wilson bounds for valid integrated ratios.",.020);
    note(.05,.116,"Spatial ratios are not exact local efficiencies (measured vs projected coordinates).",.020);
    print(c,pdf);
}
void efficiencyOverview(TCanvas& c,TFile& f,const char* pdf,int pageNo){
    header(c,f,"Integrated efficiency comparison","68.3% Wilson intervals; reference-layer matched fractions are biased",pageNo);
    TPad body("dq_overview_body","",.04,.10,.96,.88);body.Draw();body.cd();
    body.SetLeftMargin(.12);body.SetRightMargin(.05);body.SetBottomMargin(.14);body.SetTopMargin(.14);body.SetGridy();
    TH1F axisFrame("dq_eff_overview_axis","",6,-.5,5.5);axisFrame.SetDirectory(nullptr);
    axisFrame.SetMinimum(0);axisFrame.SetMaximum(110);auto* frame=&axisFrame;styleHist(frame);
    for(int d=0;d<6;++d)frame->GetXaxis()->SetBinLabel(d+1,Form("L%d %s",d,isTracker[d]?"ref":"DUT"));
    frame->GetXaxis()->SetLabelSize(.045);frame->GetYaxis()->SetTitle("Integrated matched-hit fraction [%]");frame->Draw("AXIS");
    TGraphAsymmErrors graphs[4];
    const int colors[]={kBlue+1,kRed+1,kGreen+2,kBlack};const int markers[]={20,21,22,24};
    const char* labels[]={"X/U matched","Y/V matched","XY matched","On track, >=3 other hits (ref. only)"};
    const double shift[]={-.24,-.08,.08,.24};
    for(int k=0;k<4;++k){
        graphs[k].SetMarkerStyle(markers[k]);graphs[k].SetMarkerColor(colors[k]);graphs[k].SetLineColor(colors[k]);graphs[k].SetMarkerSize(1.15);graphs[k].SetLineWidth(2);
        for(int d=0;d<6;++d){
            if(k==3&&!isTracker[d])continue;
            Pair p=k==0?matchX(d):k==1?matchY(d):k==2?matchXY(d):otherHits(d);
            Counts r=count(f,p);if(!r.valid)continue;
            int i=graphs[k].GetN();graphs[k].SetPoint(i,d+shift[k],100*r.eff);graphs[k].SetPointError(i,0,0,100*(r.eff-r.lo),100*(r.hi-r.eff));
        }
        if(graphs[k].GetN())graphs[k].Draw("P SAME");
    }
    TLegend leg(.12,.875,.96,.995);leg.SetNColumns(2);leg.SetBorderSize(0);leg.SetFillStyle(0);leg.SetTextSize(.029);
    for(int k=0;k<4;++k)leg.AddEntry(&graphs[k],labels[k],"pe");leg.Draw();
    TLine line;line.SetLineStyle(2);line.DrawLine(-.5,100,5.5,100);
    note(.15,.04,"Absent points indicate missing/invalid counts or zero trials.",.027);
    print(c,pdf);body.Clear();c.cd();
}
void rawPages(TCanvas& c,TFile& f,const char* pdf,int d,int& pages,bool sumPages,bool logCounts,bool logDensity){
    double r=positionHalfRange[d];
    page(c,f,pdf,d,"Cluster overview: all surviving clusters; X left, Y right",{
        {key("h_raw_cluster_adc_x_chargecut_layer%d",d),"X: seed peak ADC","Seed peak ADC",0,peakAdcMax},
        {key("h_raw_cluster_adc_y_chargecut_layer%d",d),"Y: seed peak ADC","Seed peak ADC",0,peakAdcMax},
        {key("h_raw_cluster_size_x_chargecut_layer%d",d),"X: cluster size","Strips per cluster",-.5,clusterSizeMax},
        {key("h_raw_cluster_size_y_chargecut_layer%d",d),"Y: cluster size","Strips per cluster",-.5,clusterSizeMax},
        {key("h_raw_cluster_pos_x_chargecut_layer%d",d),"X: cluster position","X position [mm]",-r,r},
        {key("h_raw_cluster_pos_y_chargecut_layer%d",d),"Y: cluster position","Y position [mm]",-r,r}},++pages,logCounts,logDensity);
    page(c,f,pdf,d,Form("Strips after ZS (top rows); %s (bottom row)",pairSelection),{
        {key("h_raw_xstrip_adc_chargecut_layer%d",d),"X: strip peak ADC","Strip peak ADC",0,peakAdcMax},
        {key("h_raw_ystrip_adc_chargecut_layer%d",d),"Y: strip peak ADC","Strip peak ADC",0,peakAdcMax},
        {key("h_raw_xstrip_maxtimebin_chargecut_layer%d",d),"X: peak time sample","Peak sample index (zero-based)",-.5,timeSamples-.5},
        {key("h_raw_ystrip_maxtimebin_chargecut_layer%d",d),"Y: peak time sample","Peak sample index (zero-based)",-.5,timeSamples-.5},
        {key("h_raw_charge_correlation_unique_layer%d",d),"X-Y: peak sample cluster sum ADC","X peak sample cluster sum ADC",0,clusterSumMax,"Y peak sample cluster sum ADC",0,clusterSumMax},
        {key("h_raw_pos_correlation_layer%d",d),"X-Y: cluster position","X position [mm]",-r,r,"Y position [mm]",-r,r}},++pages,logCounts,logDensity);
    if(sumPages)page(c,f,pdf,d,"Additional diagnostics: sums over samples; multiplicity as recorded",{
        {key("h_raw_xstrip_sum_adc_chargecut_layer%d",d),"X: strip waveform sum","Strip sum ADC",0,stripSumMax},
        {key("h_raw_ystrip_sum_adc_chargecut_layer%d",d),"Y: strip waveform sum","Strip sum ADC",0,stripSumMax},
        {key("h_raw_cluster_sum_adc_x_chargecut_layer%d",d),"X: cluster peak sample sum","Cluster peak sample sum ADC",0,clusterSumMax},
        {key("h_raw_cluster_sum_adc_y_chargecut_layer%d",d),"Y: cluster peak sample sum","Cluster peak sample sum ADC",0,clusterSumMax},
        {key("h_raw_x_cluster_multiplicity_layer%d",d),"X: cluster multiplicity","Clusters (zero may not be filled)",-.5,9.5},
        {key("h_raw_y_cluster_multiplicity_layer%d",d),"Y: cluster multiplicity","Clusters (zero may not be filled)",-.5,9.5}},++pages,logCounts,logDensity);
}
void trackingPages(TCanvas& c,TFile& f,const char* pdf,int& pages,bool log1,bool log2,int minTrials,long long totalTriggers,std::ofstream& csv){
    summary(c,f,pdf,++pages,csv,totalTriggers);
    efficiencyOverview(c,f,pdf,++pages);
    page(c,f,pdf,-1,"Accepted best tracks: event counts, track fit quality and multiplicity",{
        {"h_ntracks_found","Good tracks per recorded event","Good track candidates"},
        {"h_ntrack_candidates","Candidates for accepted tracks","Candidates"},
        {"h_nhits_on_best_track","Hits on best track","Number of hits"},
        {"h_chi2ndf","Track fit #chi^{2}/ndf","#chi^{2}/ndf"},
        {"h_xtrack","Track X intercept at z = 0","X [mm]"},
        {"h_ytrack","Track Y intercept at z = 0","Y [mm]"}},++pages,log1,log2);
    page(c,f,pdf,-1,"Track slopes",{{"h_xptrack","Track X slope","dx/dz"},{"h_yptrack","Track Y slope","dy/dz"}},++pages,log1,log2);
    for(int d=0;d<6;++d){
        efficiencyPage(c,f,pdf,d,++pages,log2,minTrials);
        if(isTracker[d])trackerPage(c,f,pdf,d,++pages,log2,minTrials);
        if(isTracker[d])page(c,f,pdf,d,"Residuals: inclusive (hit - fit), exclusive (fit - hit), matched (hit - fit)",{
            {key("h_xresid_gem%d_inclusive",d),"X inclusive residual","Residual [mm]"},
            {key("h_yresid_gem%d_inclusive",d),"Y inclusive residual","Residual [mm]"},
            {key("h_xresid_gem%d_exclusive",d),"X exclusive residual","Residual [mm]"},
            {key("h_yresid_gem%d_exclusive",d),"Y exclusive residual","Residual [mm]"},
            {key("h_xresidue_gem%d_tracker_exclusive",d),"X tracker-matched residual (biased)","Residual [mm]"},
            {key("h_yresidue_gem%d_tracker_exclusive",d),"Y tracker-matched residual (biased)","Residual [mm]"}},++pages,log1,log2);
        else page(c,f,pdf,d,"DUT residuals: matched 2D hit minus reference-track projection",{
            {key("h_xresidue_gem%d_tracker_exclusive",d),"X matched residual","Residual [mm]"},
            {key("h_yresidue_gem%d_tracker_exclusive",d),"Y matched residual","Residual [mm]"},
            {key("h_xresidue_x_did_hit_gem%d_tracker_exclusive",d),"X residual vs measured X","X [mm]",0,0,"X residual [mm]"},
            {key("h_yresidue_x_did_hit_gem%d_tracker_exclusive",d),"Y residual vs measured X","X [mm]",0,0,"Y residual [mm]"},
            {key("h_xresidue_y_did_hit_gem%d_tracker_exclusive",d),"X residual vs measured Y","Y [mm]",0,0,"X residual [mm]"},
            {key("h_yresidue_y_did_hit_gem%d_tracker_exclusive",d),"Y residual vs measured Y","Y [mm]",0,0,"Y residual [mm]"}},++pages,log1,log2);
        if(isTracker[d]){
            page(c,f,pdf,d,"Exclusive residuals versus measured position (leave-one-hit-out fit)",{
                {key("h_xresid_x_did_hit_gem%d_exclusive",d),"X residual vs measured X","X [mm]",0,0,"X residual [mm]"},
                {key("h_yresid_x_did_hit_gem%d_exclusive",d),"Y residual vs measured X","X [mm]",0,0,"Y residual [mm]"},
                {key("h_xresid_y_did_hit_gem%d_exclusive",d),"X residual vs measured Y","Y [mm]",0,0,"X residual [mm]"},
                {key("h_yresid_y_did_hit_gem%d_exclusive",d),"Y residual vs measured Y","Y [mm]",0,0,"Y residual [mm]"}},++pages,log1,log2);
            page(c,f,pdf,d,"Cluster properties of hits on the best track",{
                {key("h_cluster_adc_x_plane_gem%d",d),"X: cluster peak ADC","ADC"},
                {key("h_cluster_adc_y_plane_gem%d",d),"Y: cluster peak ADC","ADC"},
                {key("h_cluster_size_x_plane_gem%d",d),"X: cluster size","Strips per cluster"},
                {key("h_cluster_size_y_plane_gem%d",d),"Y: cluster size","Strips per cluster"},
                {key("h_max_timebin_x_plane_gem%d",d),"X: peak time sample","Peak sample index"},
                {key("h_max_timebin_y_plane_gem%d",d),"Y: peak time sample","Peak sample index"}},++pages,log1,log2);
        }
    }
}
} // namespace detector_quality

// Existing first five arguments are unchanged.
// tracking=true appends the new report; minTrials masks sparse spatial bins only.
// totalTriggers is optional: supply the number of replayed triggers for the system fraction.
// rawPagesEnabled=false gives a tracking-only report.
void plot_quality_results_detectors(const char* input,const char* output="",
    bool sumPages=false,bool logCounts=false,bool logDensity=true,
    bool tracking=true,int minTrials=10,long long totalTriggers=0,bool rawPagesEnabled=true){
    using namespace detector_quality;
    std::unique_ptr<TFile> f(TFile::Open(input,"READ"));
    if(!f||f->IsZombie()){std::cerr<<"Cannot open "<<input<<'\n';return;}
    bool found=false;
    for(int d=0;d<6;++d)if(get(*f,key("h_raw_cluster_adc_x_layer%d",d))||get(*f,matchXY(d).den))found=true;
    if(!found&&!get(*f,"h_ntracks_found")){std::cerr<<"No expected quality histograms; use *_data_quality_check.root\n";return;}
    if(!tracking&&!rawPagesEnabled){std::cerr<<"No report sections requested\n";return;}
    minTrials=std::max(1,minTrials);
    TString pdf=output;
    if(pdf.IsNull()){pdf=input;if(pdf.EndsWith(".root"))pdf.Remove(pdf.Length()-5);pdf+="_detectors.pdf";}
    if(!pdf.EndsWith(".pdf")){std::cerr<<"Output must end in .pdf\n";return;}
    TString folder=gSystem->DirName(pdf);
    if(gSystem->AccessPathName(folder)&&gSystem->mkdir(folder,true)!=0){std::cerr<<"Cannot create output directory "<<folder<<'\n';return;}
    bool oldBatch=gROOT->IsBatch();gROOT->SetBatch(true);TStyle saved(*gStyle);
    gStyle->SetOptStat(0);gStyle->SetOptTitle(0);gStyle->SetPalette(kViridis);gStyle->SetNumberContours(255);gStyle->SetCanvasColor(kWhite);gStyle->SetPadColor(kWhite);
    TCanvas canvas("dq_report","Detector quality report",1200,1400);
    canvas.Print(pdf+"[");int pages=0;
    if(rawPagesEnabled)for(int d=0;d<6;++d)rawPages(canvas,*f,pdf,d,pages,sumPages,logCounts,logDensity);
    TString csvName=pdf;csvName.Remove(csvName.Length()-4);csvName+="_efficiencies.csv";
    if(tracking){
        std::ofstream csv(csvName.Data());
        if(!csv)std::cerr<<"Cannot create "<<csvName<<'\n';
        else csv<<std::setprecision(10)<<"layer,role,metric,numerator_histogram,denominator_histogram,numerator,denominator,efficiency_percent,wilson_low_percent,wilson_high_percent,status\n";
        trackingPages(canvas,*f,pdf,pages,logCounts,logDensity,minTrials,totalTriggers,csv);
        if(csv)std::cout<<"Wrote "<<csvName<<'\n';
    }
    canvas.Print(pdf+"]");saved.Copy(*gStyle);gROOT->SetBatch(oldBatch);
    std::cout<<"Wrote "<<pages<<" pages to "<<pdf<<'\n';
}

