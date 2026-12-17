# M03-C — Multiple fixed aperture buoyancy

Refs #90/#102. Reuse the singular frozen-temperature Boussinesq kernel and unchanged work and density-anomaly limits. All openings remain vertical; acceleration is zero on horizontal velocity components and solid normals, and g*beta*((T_minus+T_plus)/2-T_ext) on interior vertical velocity nodes. The exterior reference and density remain caller-supplied. No wind, coupling or heat source.

For two stacked unit cells with full opposite windows, the independent pressure matrix is [[5,-1],[-1,5]]. From rest with vertical predictor w, the potential is [-w/6,w/6], corrected vertical velocity 2*w/3, and each opening exchanges |w|/3 in each direction. Test warm, cold and neutral contrast, exact singular parity, invalid inputs and anisotropic linear interpolation across four walls. This manufactured case is not a physical ventilation benchmark.
