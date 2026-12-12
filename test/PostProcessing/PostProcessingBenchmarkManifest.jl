# Compact, analytic post-processing benchmark manifest.
# These cases verify known synthetic values; they are not claims of
# independently measured or published scientific reference data.
const POSTPROCESSING_BENCHMARK_MANIFEST = (
    package = "HydroElasticFEM",
    version = "0.1.4",
    source = "analytical synthetic plane waves",
    commit = "not pinned",
    tolerance = (
        amplitude = 1e-9,
        coefficient = 1e-9,
        residual = 1e-10,
    ),
    cases = (
        (
            name = "pure_incident",
            k = 0.27,
            xs = (3.0, 7.4, 12.1, 18.8, 24.6),
            A = 0.8 * cis(0.35),
            B = 0.0 + 0im,
        ),
        (
            name = "pure_reflected",
            k = 0.27,
            xs = (3.0, 7.4, 12.1, 18.8, 24.6),
            A = 0.0 + 0im,
            B = 0.45 * cis(-1.20),
        ),
        (
            name = "pure_transmitted",
            k = 0.27,
            xs = (3.0, 7.4, 12.1, 18.8, 24.6),
            A = 1.1 * cis(0.8),
            B = 0.0 + 0im,
        ),
        (
            name = "energy_conserving_mixed_coefficients",
            k = 0.15,
            xs_in = (3.0, 7.4, 12.1, 18.8, 24.6),
            xs_out = (103.0, 107.4, 112.1, 118.8, 124.6),
            R = 0.6 * cis(0.7),
            T = sqrt(1 - 0.6^2) * cis(-1.1),
            reference_A = 0.0,
        ),
    ),
)
