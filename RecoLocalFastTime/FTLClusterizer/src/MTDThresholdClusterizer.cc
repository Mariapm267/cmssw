// Our own includes
#include "RecoLocalFastTime/FTLClusterizer/interface/MTDArrayBuffer.h"
#include "RecoLocalFastTime/FTLClusterizer/interface/MTDThresholdClusterizer.h"
#include "RecoLocalFastTime/FTLClusterizer/interface/BTLRecHitsErrorEstimatorIM.h"

#include "DataFormats/ForwardDetId/interface/BTLDetId.h"
#include "DataFormats/ForwardDetId/interface/ETLDetId.h"

#include "Geometry/MTDGeometryBuilder/interface/ProxyMTDTopology.h"
#include "Geometry/MTDGeometryBuilder/interface/RectangularMTDTopology.h"
#include "Geometry/MTDCommonData/interface/MTDTopologyMode.h"

#include "FWCore/MessageLogger/interface/MessageLogger.h"

// STL
#include <stack>
#include <vector>
#include <iostream>
#include <atomic>
#include <cmath>
using namespace std;

//----------------------------------------------------------------------------
//! Constructor:
//----------------------------------------------------------------------------
MTDThresholdClusterizer::MTDThresholdClusterizer(edm::ParameterSet const& conf)
    :  // Get energy thresholds
      theHitThreshold(conf.getParameter<double>("HitThreshold")),
      theSeedThreshold(conf.getParameter<double>("SeedThreshold")),
      theClusterThreshold(conf.getParameter<double>("ClusterThreshold")),
      theTimeThreshold(conf.getParameter<double>("TimeThreshold")),
      thePositionThreshold(conf.getParameter<double>("PositionThreshold")),
      theETLEnergyScale(conf.getParameter<double>("ETLEnergyScale")),
      theNumOfRows(0),
      theNumOfCols(0),
      theCurrentId(0),
      theBuffer(theNumOfRows, theNumOfCols),
      bufferAlreadySet(false) {}
/////////////////////////////////////////////////////////////////////////////
MTDThresholdClusterizer::~MTDThresholdClusterizer() {}

// Configuration descriptions
void MTDThresholdClusterizer::fillPSetDescription(edm::ParameterSetDescription& desc) {
  desc.add<double>("HitThreshold", 0.);
  desc.add<double>("SeedThreshold", 0.);
  desc.add<double>("ClusterThreshold", 0.);
  desc.add<double>("TimeThreshold", 10.);
  desc.add<double>("PositionThreshold", -1.0);
  desc.add<double>("ETLEnergyScale", 0.015);
}

//----------------------------------------------------------------------------
//!  Prepare the Clusterizer to work on a particular DetUnit.  Re-init the
//!  size of the panel/plaquette (so update nrows and ncols),
//----------------------------------------------------------------------------
bool MTDThresholdClusterizer::setup(const MTDGeometry* geom, const MTDTopology* topo, const DetId& id) {
  theCurrentId = id;
  //using geopraphicalId here
  const auto& thedet = geom->idToDet(id);
  if (thedet == nullptr) {
    throw cms::Exception("MTDThresholdClusterizer")
        << "GeographicalID: " << std::hex << id.rawId() << " is invalid!" << std::dec << std::endl;
    return false;
  }
  const ProxyMTDTopology& topoproxy = static_cast<const ProxyMTDTopology&>(thedet->topology());
  const RectangularMTDTopology& topol = static_cast<const RectangularMTDTopology&>(topoproxy.specificTopology());

  // Get the new sizes.
  unsigned int nrows = topol.nrows();     // rows in x
  unsigned int ncols = topol.ncolumns();  // cols in y

  theNumOfRows = nrows;  // Set new sizes
  theNumOfCols = ncols;

  LogDebug("MTDThresholdClusterizer") << "Buffer size [" << theNumOfRows + 1 << "," << theNumOfCols + 1 << "]";

  if (nrows > theBuffer.rows() || ncols > theBuffer.columns()) {  // change only when a larger is needed
    // Resize the buffer
    theBuffer.setSize(nrows, ncols);
    bufferAlreadySet = true;
  }

  return true;
}
//----------------------------------------------------------------------------
//!  \brief Cluster the BTL hits (BTLRecHit), converted from the SoA RecHits.
//!
//!  The hit is converted to ClusterizerHit: time = time1, position and position error from the hit.
//!  The BTLRecHit energy is in GeV; it is converted to MeV, so that the cluster energy keeps the unit
//!  of the old chain for the downstream code (merged clusters, validation).
//!  In the module topology a BTL module is 1 row x 16 columns: the crystal index, stored as row in the
//!  BTLRecHit, is the column, and the row is always 0.
//----------------------------------------------------------------------------
void MTDThresholdClusterizer::clusterize(const BTLRecHitCollection& input,
                                         const MTDGeometry* geom,
                                         const MTDTopology* topo,
                                         FTLClusterCollection& output) {
  std::vector<ClusterizerHit> hits;
  hits.reserve(input.size());
  for (const auto& hit : input) {
    hits.push_back({hit.detId(),
                    0,
                    hit.row(),
                    hit.energy() * 1000.f,  // GeV -> MeV
                    hit.time1(),
                    hit.time1_error(),
                    hit.position(),
                    hit.position_error()});
  }
  clusterizeHits(hits, geom, topo, output);
}

//----------------------------------------------------------------------------
//!  \brief Cluster the ETL hits (ETLRecHit), converted from the SoA RecHits.
//!
//!  The ETLRecHit has no energy (not measured by the ETROC): the energy is the time over
//!  threshold times a calibration constant (as in the old chain). The position is not used for the ETL.
//----------------------------------------------------------------------------
void MTDThresholdClusterizer::clusterize(const ETLRecHitCollection& input,
                                         const MTDGeometry* geom,
                                         const MTDTopology* topo,
                                         FTLClusterCollection& output) {
  std::vector<ClusterizerHit> hits;
  hits.reserve(input.size());
  for (const auto& hit : input) {
    hits.push_back(
        {hit.detId(), hit.row(), hit.column(), hit.tot() * theETLEnergyScale, hit.toa(), hit.toa_error(), -1.f, -1.f});
  }
  clusterizeHits(hits, geom, topo, output);
}

//----------------------------------------------------------------------------
//!  \brief The clustering itself, on hits in the common description (ClusterizerHit).
//----------------------------------------------------------------------------
void MTDThresholdClusterizer::clusterizeHits(const std::vector<ClusterizerHit>& input,
                                             const MTDGeometry* geom,
                                             const MTDTopology* topo,
                                             FTLClusterCollection& output) {
  RecHitIterator begin = input.begin();
  RecHitIterator end = input.end();

  // Do not bother for empty detectors
  if (begin == end) {
    edm::LogInfo("MTDThresholdClusterizer") << "No hits to clusterize";
    return;
  }

  LogDebug("MTDThresholdClusterizer") << "Input collection " << input.size();
  assert(output.empty());

  std::set<unsigned> geoIds;
  std::multimap<unsigned, unsigned> geoIdToIdx;

  unsigned index = 0;
  for (const auto& hit : input) {
    MTDDetId mtdId = MTDDetId(hit.id);
    if (mtdId.subDetector() != MTDDetId::FastTime) {
      throw cms::Exception("MTDThresholdClusterizer")
          << "MTDDetId: " << std::hex << mtdId.rawId() << " is invalid!" << std::dec << std::endl;
    }

    if (mtdId.mtdSubDetector() == MTDDetId::BTL) {
      BTLDetId hitId(hit.id);
      //for BTL topology gives different layout id
      DetId geoId = hitId.geographicalId(MTDTopologyMode::crysLayoutFromTopoMode(topo->getMTDTopologyMode()));
      geoIdToIdx.emplace(geoId, index);
      geoIds.emplace(geoId);
      ++index;
    } else if (mtdId.mtdSubDetector() == MTDDetId::ETL) {
      ETLDetId hitId(hit.id);
      DetId geoId = hitId.geographicalId();
      geoIdToIdx.emplace(geoId, index);
      geoIds.emplace(geoId);
      ++index;
    } else {
      throw cms::Exception("MTDThresholdClusterizer")
          << "MTDDetId: " << std::hex << mtdId.rawId() << " is invalid!" << std::dec << std::endl;
    }
  }

  //cluster hits within geoIds (modules)
  for (unsigned id : geoIds) {
    //  Set up the clusterization on this DetId.
    if (!setup(geom, topo, DetId(id)))
      return;

    auto range = geoIdToIdx.equal_range(id);
    LogDebug("MTDThresholdClusterizer") << "Matching Ids for " << std::hex << id << std::dec << " ["
                                        << range.first->second << "," << range.second->second << "]";

    //  Copy MTDRecHits to the buffer array; select the seed hits
    //  on the way, and store them in theSeeds.
    for (auto itr = range.first; itr != range.second; ++itr) {
      const unsigned hitidx = itr->second;
      copy_to_buffer(begin + hitidx, geom, topo);
    }

    FTLClusterCollection::FastFiller clustersOnDet(output, id);

    for (unsigned int i = 0; i < theSeeds.size(); i++) {
      if (theBuffer.energy(theSeeds[i]) > theSeedThreshold) {  // Is this seed still valid?
        //  Make a cluster around this seed
        const FTLCluster& cluster = make_cluster(theSeeds[i]);

        //  Check if the cluster is above threshold
        if (cluster.energy() > theClusterThreshold) {
          LogDebug("MTDThresholdClusterizer")
              << "putting in this cluster " << i << " #hits:" << cluster.size() << " E:" << cluster.energy()
              << " T +/- DT:" << cluster.time() << " +/- " << cluster.timeError() << " X:" << cluster.x()
              << " Y:" << cluster.y() << " xpos +/- err " << cluster.getClusterPosX() << " +/- "
              << cluster.getClusterErrorX();
          clustersOnDet.push_back(cluster);
        }
      }
    }

    // Erase the seeds.
    theSeeds.clear();
    //  Need to clean unused hits from the buffer array.
    for (auto itr = range.first; itr != range.second; ++itr) {
      const unsigned hitidx = itr->second;
      clear_buffer(begin + hitidx);
    }
  }
}

//----------------------------------------------------------------------------
//!  \brief Clear the internal buffer array.
//!
//!  MTDs which are not part of recognized clusters are NOT ERASED
//!  during the cluster finding.  Erase them now.
//!
//----------------------------------------------------------------------------
void MTDThresholdClusterizer::clear_buffer(RecHitIterator itr) { theBuffer.clear(itr->row, itr->column); }

//----------------------------------------------------------------------------
//! \brief Copy the hit into the buffer, identify seeds.
//----------------------------------------------------------------------------
void MTDThresholdClusterizer::copy_to_buffer(RecHitIterator itr, const MTDGeometry* geom, const MTDTopology* topo) {
  MTDDetId mtdId = MTDDetId(itr->id);
  int row = itr->row;
  int col = itr->column;
  GeomDetEnumerators::Location subDet = GeomDetEnumerators::invalidLoc;
  float energy = itr->energy;
  float time = itr->time;
  float timeError = itr->timeError;
  float position = itr->position;
  float positionError = itr->positionError;
  float xpos = 0.f;
  // position is the longitudinal offset that should be added into local x for bars in phi geometry
  LocalPoint local_point(0, 0, 0);
  LocalError local_error(0, 0, 0);
  if (mtdId.mtdSubDetector() == MTDDetId::BTL) {
    subDet = GeomDetEnumerators::barrel;
    BTLDetId id = itr->id;
    DetId geoId = id.geographicalId(MTDTopologyMode::crysLayoutFromTopoMode(topo->getMTDTopologyMode()));
    const auto& det = geom->idToDet(geoId);
    const ProxyMTDTopology& topoproxy = static_cast<const ProxyMTDTopology&>(det->topology());
    const RectangularMTDTopology& topol = static_cast<const RectangularMTDTopology&>(topoproxy.specificTopology());

    LocalPoint lp_pixel(position, 0, 0);
    local_point = topol.pixelToModuleLocalPoint(lp_pixel, row, col);
    BTLRecHitsErrorEstimatorIM btlError(det, local_point);
    local_error = (positionError > 0.f) ? btlError.localError(positionError) : btlError.localError();
    xpos = local_point.x();
  } else if (mtdId.mtdSubDetector() == MTDDetId::ETL) {
    subDet = GeomDetEnumerators::endcap;
    ETLDetId id = itr->id;
    DetId geoId = id.geographicalId();
    const auto& det = geom->idToDet(geoId);
    const ProxyMTDTopology& topoproxy = static_cast<const ProxyMTDTopology&>(det->topology());
    const RectangularMTDTopology& topol = static_cast<const RectangularMTDTopology&>(topoproxy.specificTopology());

    LocalPoint lp_pixel(0, 0, 0);
    local_point = topol.pixelToModuleLocalPoint(lp_pixel, row, col);
  }

  LogDebug("MTDThresholdClusterizer") << "DetId " << mtdId.rawId() << " subd " << mtdId.mtdSubDetector() << " row/col "
                                      << row << " / " << col << " energy " << energy << " time " << time
                                      << " time error " << timeError << " local_point " << local_point.x() << " "
                                      << local_point.y() << " " << local_point.z() << " local error "
                                      << std::sqrt(local_error.xx()) << " " << std::sqrt(local_error.yy()) << " xpos "
                                      << xpos;
  if (energy > theHitThreshold) {
    theBuffer.set(row, col, subDet, energy, time, timeError, local_error, local_point, xpos);
    if (energy > theSeedThreshold)
      theSeeds.push_back(FTLCluster::FTLHitPos(row, col));
    //sort seeds?
  }
}

//----------------------------------------------------------------------------
//!  \brief The actual clustering algorithm: group the neighboring hits around the seed.
//----------------------------------------------------------------------------
FTLCluster MTDThresholdClusterizer::make_cluster(const FTLCluster::FTLHitPos& hit) {
  //First we acquire the seeds for the clusters

  GeomDetEnumerators::Location seed_subdet = theBuffer.subDet(hit.row(), hit.col());
  float seed_energy = theBuffer.energy(hit.row(), hit.col());
  float seed_time = theBuffer.time(hit.row(), hit.col());
  float seed_time_error = theBuffer.time_error(hit.row(), hit.col());
  auto const seedPoint = theBuffer.local_point(hit.row(), hit.col());
  double seed_error_xx = theBuffer.local_error(hit.row(), hit.col()).xx();
  double seed_error_yy = theBuffer.local_error(hit.row(), hit.col()).yy();
  double seed_xpos = theBuffer.xpos(hit.row(), hit.col());
  theBuffer.clear(hit);

  AccretionCluster acluster;
  acluster.add(hit, seed_energy, seed_time, seed_time_error);

  // for BTL position along crystals add auxiliary vectors
  std::array<float, AccretionCluster::MAXSIZE> pixel_x{{-99999.}};
  std::array<float, AccretionCluster::MAXSIZE> pixel_errx2{{-99999.}};
  if (seed_subdet == GeomDetEnumerators::barrel) {
    pixel_x[acluster.top()] = seed_xpos;
    pixel_errx2[acluster.top()] = seed_error_xx;
  }

  bool stopClus = false;
  //Here we search all hits adjacent to all hits in the cluster.
  while (!acluster.empty() && !stopClus) {
    //This is the standard algorithm to find and add a hit
    auto curInd = acluster.top();
    acluster.pop();
    for (auto c = std::max(0, int(acluster.y[curInd] - 1));
         c < std::min(int(acluster.y[curInd] + 2), int(theBuffer.columns())) && !stopClus;
         ++c) {
      for (auto r = std::max(0, int(acluster.x[curInd] - 1));
           r < std::min(int(acluster.x[curInd] + 2), int(theBuffer.rows())) && !stopClus;
           ++r) {
        LogDebug("MTDThresholdClusterizer")
            << "Clustering subdet " << seed_subdet << " around " << curInd << " X,Y = " << acluster.x[curInd] << ","
            << acluster.y[curInd] << " r,c = " << r << "," << c << " energy,time = " << theBuffer.energy(r, c) << " "
            << theBuffer.time(r, c);
        if (theBuffer.energy(r, c) > theHitThreshold) {
          if (std::abs(theBuffer.time(r, c) - seed_time) >
              theTimeThreshold *
                  sqrt(theBuffer.time_error(r, c) * theBuffer.time_error(r, c) + seed_time_error * seed_time_error))
            continue;
          if ((seed_subdet == GeomDetEnumerators::barrel) && (theBuffer.subDet(r, c) == GeomDetEnumerators::barrel) &&
              (thePositionThreshold > 0)) {
            double hit_error_xx = theBuffer.local_error(r, c).xx();
            double hit_error_yy = theBuffer.local_error(r, c).yy();
            if (((theBuffer.local_point(r, c) - seedPoint).mag2()) >
                thePositionThreshold * thePositionThreshold *
                    (hit_error_xx + seed_error_xx + hit_error_yy + seed_error_yy))
              continue;
          }
          FTLCluster::FTLHitPos newhit(r, c);
          if (!acluster.add(newhit, theBuffer.energy(r, c), theBuffer.time(r, c), theBuffer.time_error(r, c))) {
            stopClus = true;
            break;
          }
          if (theBuffer.subDet(r, c) == GeomDetEnumerators::barrel) {
            pixel_x[acluster.top()] = theBuffer.xpos(r, c);
            pixel_errx2[acluster.top()] = theBuffer.local_error(r, c).xx();
          }
          theBuffer.clear(newhit);
        }
      }
    }
  }  // while accretion

  FTLCluster cluster(theCurrentId,
                     acluster.isize,
                     acluster.energy.data(),
                     acluster.time.data(),
                     acluster.timeError.data(),
                     acluster.x.data(),
                     acluster.y.data(),
                     acluster.xmin,
                     acluster.ymin);

  // For BTL compute the optimal position along crystal and uncertainty on it in absolute length units

  if (seed_subdet == GeomDetEnumerators::barrel) {
    float sumW(0.f), sumXW(0.f), sumXW2(0.f);
    for (unsigned int index = 0; index < acluster.top(); index++) {
      sumW += acluster.energy[index];
      sumXW += acluster.energy[index] * pixel_x[index];
      sumXW2 += acluster.energy[index] * acluster.energy[index] * pixel_errx2[index];
    }
    cluster.setClusterPosX(sumXW / sumW);
    cluster.setClusterErrorX(std::sqrt(sumXW2) / sumW);
  }

  return cluster;
}
