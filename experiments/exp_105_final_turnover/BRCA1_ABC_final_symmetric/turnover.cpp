
#include "application/simulation/Simulation.h"
#include "application/bootstrapping/BootstrappingMetrics.h"
#include "domain/cell/CellFactory.h"
#include "domain/cell/AgenticCell.h"
#include "domain/gene/GenomeFactory.h"
#include "domain/adapters/FixedNoise.h"
#include "domain/adapters/RandomNoise.h"
#include "domain/adapters/NullLogger.h"
#include <iostream>
#include <iomanip>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <fstream>
#include <algorithm>
#include <array>
#include <random>
#include <map>
using namespace domain;
using application::bootstrapping::makeCellSeed;
auto logger=std::make_shared<adapters::NullLogger>();
auto make_cell(double b,double m,double d,double nu,double ld,double hd,double drift,double th1,double th2,std::unique_ptr<INoiseSource> noise,double kappa=2.){
 auto g=genome_factory::makeDefaultGenome({{"BRCA1",b},{"TP53",m}},{{"BRCA1",0.0},{"TP53",0.0}},logger);
 return CellFactory::createCustomCell(std::move(noise),g,ld,hd,d,nu,true,th1,th2,logger,0.,kappa,drift);
}
auto fixed_cell(double b,double m,double d){
 return make_cell(b,m,d,d,0.,0.,0.,2.,5.,std::make_unique<adapters::FixedNoise>(CellNoise{0.}));
}
void check(bool b,const char* s){if(!b)throw std::runtime_error(s);std::cout<<"PASS "<<s<<"\n";}
// Independent Poisson births per Tumoral parent; sums within a founder are Poisson(N*(G-1)).
void poisson_expand(Tissue& tissue, double G, uint64_t tissue_key, int year){
 auto parents=tissue.getLiveCells();
 const auto key=adapters::streams::mix(adapters::streams::mix(0x504f4953534f4e31ULL,tissue_key),year);
 for(auto* cell:parents){
  if(!cell->isNeoplastic()) continue;
  auto* parent=dynamic_cast<AgenticCell*>(cell);
  if(!parent) throw std::logic_error("Poisson growth requires AgenticCell");
  std::mt19937_64 rng(adapters::streams::mix(key,parent->getSeed()));
  std::poisson_distribution<int> births(G-1.0);
  const int count=births(rng);
  for(int j=0;j<count;++j) tissue.addCell(parent->clone());
 }
}
void tests(){
 Tissue death(logger); death.setMaxHealthyCells(2); death.setBackgroundDeath(1.,123);
 death.addCell(fixed_cell(0.,0.,1.)); death.addCell(fixed_cell(0.,0.,1.)); death.live();
 check(death.size()==0 && death.lastBackgroundDeaths()==2 && death.lastBirthCount()==0 && !death.isSaturated(),"physiological death precedes mutation and division; extinction not saturation");
 Tissue t(logger);t.setMaxHealthyCells(2);
 t.addCell(fixed_cell(1.,0.,1.));t.addCell(fixed_cell(0.,0.,1.));
 t.live();
 check(t.lastBirthCount()==1,"same-cycle replacement; only viable parent divides");
 check(t.lastDeathCount()==0 && t.size()==3,"non-viable parent retained until checkpoint");
 check(t.getLiveCells().size()==2,"viable denominator and capacity");
 check(t.getCellsByStage(CellLifeStage::DEAD).size()==1,"one retained non-viable cell");
 t.live();
 check(t.lastDeathCount()==1 && t.size()==2 && t.getLiveCells().size()==2,"physical removal in next cycle");
 check(t.lastBirthCount()==0,"surplus daughters discarded at capacity");
 Tissue extinct(logger); extinct.setMaxHealthyCells(1); extinct.addCell(fixed_cell(1.,0.,1.));extinct.live();
 check(extinct.getLiveCells().empty() && extinct.lastBirthCount()==0 && !extinct.isSaturated(),"extinction not tumour saturation");
 application::Simulation s(2);s.setMaxHealthyCells(2);s.addCell(fixed_cell(1.,0.,1.));s.addCell(fixed_cell(0.,0.,0.));s.run();
 check(s.populationTracker().snapshots().at(1).alive_cells==1,"actual Simulation snapshot excludes non-viable parent");
 Tissue tm(logger);tm.setMaxHealthyCells(2);
 tm.addCell(fixed_cell(0.,0.,0.));tm.addCell(fixed_cell(0.,0.,0.));
 auto g=genome_factory::makeDefaultGenome({{"BRCA1",0.},{"TP53",0.}},{{"BRCA1",0.},{"TP53",0.}},logger);
 g.mutate("TP53");g.mutate("TP53");
 tm.addCell(CellFactory::createCustomCell(std::make_unique<adapters::FixedNoise>(CellNoise{0.}),g,5.,5.,0.,1.,true,2.,5.,logger,0.,2.,0.));
 tm.live();
 check(tm.getCellsByStage(CellLifeStage::TUMORAL).size()==2 && tm.getLiveCells().size()==4,"Tumoral expansion beyond preneoplastic cap");
 tm.setBackgroundDeath(1.,42); tm.live();
 check(tm.lastBackgroundDeaths()==2 && tm.getLiveCells().size()==2 && tm.isSaturated(),"Tumoral cells exempt from physiological death");
 double mean=0.;
 for(int i=0;i<256;++i){
  Tissue tp(logger);tp.setMaxHealthyCells(2);
  tp.addCell(fixed_cell(0.,0.,0.));
  tp.addCell(CellFactory::createCustomCell(adapters::RandomNoise::fromKey(10000+i),g,5.,5.,0.,0.,true,2.,5.,logger,0.,2.,0.));
  tp.live(); auto before=tp.getCellsByStage(CellLifeStage::TUMORAL);
  if(before.size()!=1) throw std::logic_error("test founder count");
  auto* parent=before[0]; const auto founder=parent->getFounderLineageId(); const auto age=parent->getAge(); const auto d1=parent->getD1(),d2=parent->getD2();
  poisson_expand(tp,4.,10000+i,1);
  auto after=tp.getCellsByStage(CellLifeStage::TUMORAL);
  if(tp.getLiveCells().size()!=after.size()+1 || parent->getAge()!=age) throw std::logic_error("Poisson changed non-tumoral population or age");
  for(auto* c:after) if(c->getFounderLineageId()!=founder || c->getD1()!=d1 || c->getD2()!=d2 || c->getBRCA1Status()!=parent->getBRCA1Status() || c->getTP53Status()!=parent->getTP53Status() || (c!=parent && c->getAge()!=0)) throw std::logic_error("Poisson inheritance");
  mean+=after.size()/256.;
 }
 check(std::abs(mean-4.)<0.45,"Poisson G=4 mean and inherited state, unchanged healthy population (256 draws)");
 std::cout<<"Observed expansion mean: "<<mean<<"\n";

}
struct Inspect : application::Simulation {
 using Simulation::Simulation;
 domain::Tissue& tissue(){return tissue_;}
 void snapshot(int y){captureAnnualSnapshot(y);}
};
struct Result{int onset_lineages=-1,onset_lineages_ge10pct=-1,onset_largest_lineage=-1; double thetaD2_tissue=0., z_thetaD2=0.; int first_tumor_n=-1,first_null_n=-1,onset_tumor_n=-1,onset_null_n=-1,onset=-1,absolute=-1,founder=-1,prehealthy=1000,minhealthy=1000,baseline80=-1,healthy80=-1,stop=80, capviolation=0, background_deaths=0; std::array<int,81> healthy_history{}; Result(){healthy_history.fill(-1);healthy_history[0]=1000;} };
int main(int argc,char**argv){
 if(argc==2 && std::string(argv[1])=="test"){tests();return 0;}
 if(argc!=14 && argc!=15 && argc!=17 && argc!=18 && argc!=19){std::cerr<<"d xi ld nu n seed cap drift th1 th2 ratio kappa mode [tumor_fraction [muB muT [tauT [sigmaThetaD2]]]]\n";return 1;}
 double d=atof(argv[1]),xi=atof(argv[2]),ld=atof(argv[3]),nu=atof(argv[4]),drift=atof(argv[8]),th1=atof(argv[9]),th2=atof(argv[10]);
 int n=atoi(argv[5]),cap=atoi(argv[7]); uint64_t start=std::stoull(argv[6]); double ratio=atof(argv[11]),kappa=atof(argv[12]); std::string mode=argv[13]; double tumor_fraction=argc>=15?std::stod(argv[14]):0.05; if(!(tumor_fraction>0 && tumor_fraction<=1)) throw std::runtime_error("invalid tumor fraction");
 double q=d/(1+d),m=2*q/(1+xi+sqrt((1+xi)*(1+xi)-4*xi*q)),b=xi*m;
 double delta0=0.;
 const bool poisson=argc>=18;
 const double sigma=argc==19?std::stod(argv[18]):0.;
 if(!(sigma>=0. && sigma<=1. && th2>0. && std::isfinite(th2))) throw std::runtime_error("invalid thetaD2/sigma");
 double G=1.;
 if(poisson){double tau=std::stod(argv[17]);if(!(tau>=0.1 && tau<=10.))throw std::runtime_error("tauT must be 0.1..10 years"); G=std::exp2(1./tau);nu=0.;}
 if(argc>=17){
   b=std::stod(argv[15]); m=std::stod(argv[16]);
   if(!(d>=0 && d<=1 && b>=0 && b<1 && m>=0 && m<1 && mode=="wide")) throw std::runtime_error("invalid explicit probabilities or mode");
   delta0=1.-1./((1.-b)*(1.-m)*(1.+d));
   if(delta0 < -1e-12 || delta0>=1) throw std::runtime_error("infeasible neutrality");
   delta0=std::max(0.,delta0);
 }
 std::vector<Result> rr(n);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<n;++i){
  // One separate tissue-level draw, common across sigma conditions for the same ID.
  auto& r=rr[i];
  if(argc==19){
   std::mt19937_64 rng(adapters::streams::mix(0x5448455441443231ULL,start+i));
   r.z_thetaD2=std::normal_distribution<double>(0.,1.)(rng);
  }
  r.thetaD2_tissue=sigma==0.?th2:th2*std::exp(sigma*r.z_thetaD2-0.5*sigma*sigma);
  Inspect sim(80);sim.setMaxHealthyCells(cap);
  for(int j=0;j<1000;++j)sim.addCell(make_cell(b,m,d,nu,ld,ratio*ld,drift,th1,r.thetaD2_tissue,mode=="legacy" ? std::make_unique<adapters::RandomNoise>(makeCellSeed(start+i,j)) : adapters::RandomNoise::fromKey(adapters::streams::initialCellKey(start+i,j)),kappa));
  auto& t=sim.tissue(); t.setBackgroundDeath(delta0,start+i);
  
  for(int y=1;y<=80;++y){
   t.live(); r.background_deaths+=t.lastBackgroundDeaths(); auto live=t.getLiveCells(); int tumor=0, null_tumor=0; for(auto* cell:live) if(cell->isNeoplastic()) { ++tumor; if(cell->hasBRCA1Mutation()) ++null_tumor; } int alive=live.size(); int healthy=alive-tumor;
   if(r.onset<0) r.healthy_history[y]=healthy;
   if(cap>0 && healthy>cap)r.capviolation++;
   if(r.founder<0 && tumor>0){r.founder=y;r.first_tumor_n=tumor;r.first_null_n=null_tumor;}
   if(poisson && tumor>0){
    poisson_expand(t,G,start+i,y); live=t.getLiveCells(); tumor=0; null_tumor=0;
    for(auto* cell:live) if(cell->isNeoplastic()){++tumor;if(cell->hasBRCA1Mutation())++null_tumor;}
    alive=live.size(); if(alive-tumor!=healthy)throw std::logic_error("Poisson expansion changed healthy population");
   }
   if(r.onset<0){r.minhealthy=std::min(r.minhealthy,healthy);if(alive>0 && double(tumor)/alive>=tumor_fraction){r.onset=y;r.prehealthy=healthy;r.onset_tumor_n=tumor;r.onset_null_n=null_tumor; std::map<uint64_t,int> founders; for(auto* c:live) if(c->isNeoplastic()) ++founders[c->getFounderLineageId()]; r.onset_lineages=founders.size(); r.onset_lineages_ge10pct=0; r.onset_largest_lineage=0; for(auto [id,count]:founders){r.onset_lineages_ge10pct+=(10*count>=tumor);r.onset_largest_lineage=std::max(r.onset_largest_lineage,count);}}}
   if(r.absolute<0 && tumor>=50)r.absolute=y;
   if(y==80){r.baseline80=t.getCellsByStage(CellLifeStage::BASELINE).size();r.healthy80=healthy;}
   if(t.isSaturated() || (mode=="wide" && r.onset>=0 && r.absolute>=0)){r.stop=y;break;}
  }
 }
 std::cout<<"seed,onset_year,absolute50_year,first_tumoral_year,healthy_at_onset,min_healthy_before_onset,baseline80,healthy80,stop_year,cap_violation";
 for(int y=0;y<=80;y++) std::cout<<",healthy_"<<y; std::cout<<",background_deaths,first_tumor_n,first_null_n,onset_tumor_n,onset_null_n,thetaD2_tissue,z_thetaD2,onset_lineages,onset_lineages_ge10pct,onset_largest_lineage\n";
 std::cout<<std::setprecision(17);
 for(int i=0;i<n;++i){auto&r=rr[i];std::cout<<start+i<<","<<r.onset<<","<<r.absolute<<","<<r.founder<<","<<(r.onset<0?-1:r.prehealthy)<<","<<r.minhealthy<<","<<r.baseline80<<","<<r.healthy80<<","<<r.stop<<","<<r.capviolation; for(auto h:r.healthy_history)std::cout<<","<<h;std::cout<<","<<r.background_deaths<<","<<r.first_tumor_n<<","<<r.first_null_n<<","<<r.onset_tumor_n<<","<<r.onset_null_n<<","<<r.thetaD2_tissue<<","<<r.z_thetaD2<<","<<r.onset_lineages<<","<<r.onset_lineages_ge10pct<<","<<r.onset_largest_lineage<<"\n";}
}
