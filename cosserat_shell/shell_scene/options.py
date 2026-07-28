"""Non-default experimental and diagnostic switches for shell examples."""

FRAME_INTERACTION_MASS_ENABLED = False
FRAME_INTERACTION_MASS_SCALE = 1.0

FORCEFIELD_FIXED_ENERGY_COLORS = {
    "drawColorQuantity": "energyDensity",
    "drawAutoRange": False,
    "drawEnergyMin": 0.0,
    "drawEnergyMax": 0.5,
    "drawOverlayAlpha": 0.65,
    "drawSamplesPerSection": 6,
    "drawSamplesPerStrip": 6,
}

FULL_HARDWARE_PARALLEL_ASSEMBLY = {
    "parallelAssembly": True,
    "parallelAssemblyThreads": 0,
    "parallelAssemblyMinGaussPoints": 64,
}
