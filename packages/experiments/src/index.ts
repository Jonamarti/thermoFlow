export {
  parseDiffusionBenchmarkConfig,
  type DiffusionBenchmarkConfig,
} from "./diffusion-config.js";
export { runDiffusionBenchmark } from "./diffusion-benchmark.js";

export {
  runConvectionBenchmark,
  runFineTransientVelocityPilot,
  runFastTransientVelocityCampaign,
  runFastTemporalVelocitySensitivity,
  type FastTemporalVelocitySuite,
  type FastTransientVelocitySuite,
  type FastTransientProgress,
  type FineTransientVelocitySuite,
  runTransientVelocityRefinement,
  type TransientVelocitySuite,
} from "./convection-benchmark.js";

export { runThermalBoundaryBenchmark } from "./thermal-boundary-benchmark.js";

export { runCubicCavityBenchmark, type CubicCavityConfig } from "./cubic-cavity-benchmark.js";

export { estimateIsothermalXWallPower, type XWallPowerEstimate } from "./wall-reconstruction.js";

export {
  diagnoseDonorCellThermalMixing,
  type ThermalMixingDiagnostics,
} from "./thermal-mixing-diagnostics.js";

export {
  diagnoseVelocityPeakSampling,
  type ComponentVelocityPeak,
  type VelocityPeakSample,
  type VelocityPeakLineFit,
} from "./velocity-peak-sampling.js";

export { runRobinCoolingBenchmark, type RobinCoolingSuite } from "./robin-cooling-benchmark.js";

export { runApertureRefinement, type ApertureRefinementSuite } from "./aperture-refinement.js";

export {
  restrictApertureObservation,
  compareApertureObservations,
  type ApertureObservation,
  type ApertureFieldDifference,
} from "./aperture-observation.js";
