import FWCore.ParameterSet.Config as cms
from RecoLocalFastTime.FTLClusterizer.mtdClusterProducer_cfi import mtdClusterProducer
from RecoLocalFastTime.FTLRecProducers.mtdRecHits_cfi import etlRecHitsSoA

# ETL energy = tot * the ETL calibration constant of the RecHits
mtdClusters = mtdClusterProducer.clone(ETLEnergyScale = etlRecHitsSoA.calibrationConstant.value())
