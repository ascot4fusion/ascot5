"""Verify that the 1D moment diagnostics collect the same data as the regular
distribution histograms.
"""
import numpy as np
import unyt

import pytest

from a5py import SimulationOptions
from a5py import plotting as a5plt
from a5py.engine.auxiliary import rhotheta2rz
from a5py.templates import PremadeMagneticField

from helpers import assert_isclose


@pytest.mark.parametrize(
    "method",
    [
        "go",
        "gc-fixedstep",
        pytest.param("gc-adaptive", marks=pytest.mark.skip(
            reason="Adaptive orbit-following intermittently stalls for markers "
            "near the magnetic axis so that the simulation never finishes",
            )),
    ],
)
def test_moments_density(ascot, method, inspect, plot):
    """Verify that the density moment reproduces a flat radial profile.

    Markers with total weight 1 are distributed uniformly in rho and their
    rho stays approximately constant, so the density collected in each rho
    bin divided by the bin width should be equal to the simulation time.
    The density moment should also agree with a rho histogram, which collects
    the same quantity.
    """
    nmrk, rho_bins = 500, 10
    simtime = 1e-5 if method == "go" else 1e-3
    if not inspect:
        parameters = SimulationOptions.from_dict(
            physics={
                "enable_orbit_following": True,
            },
            endconditions={
                "activate_simulation_time_limits": True,
                "max_mileage": simtime,
            },
            moments={"rho_bins": rho_bins},
            histograms=[
                {
                    "dimensions": [
                        ("rho", 0.0*unyt.dimensionless,
                         1.0*unyt.dimensionless, rho_bins),
                    ],
                    "charge_interval": (2, 2),
                },
            ],
        )
        if method == "go":
            parameters.simulation.mode = "gyro-orbit"
            parameters.simulation.timestep = 1e-9
        else:
            parameters.simulation.mode = "guiding-center"
            parameters.simulation.timestep = 1e-7
            if method == "gc-fixedstep":
                parameters.simulation.enable_adaptive = False

        PremadeMagneticField(ascot, field="iter-circular").create_input()
        ascot.data.create_efieldcartesian(
            exyz=np.array([0, 0, 0])*unyt.V/unyt.m,
            )

        # Markers are placed at the centers of nmrk equal intervals so that
        # each rho bin has the same number of markers and none are on the
        # boundary rho = 1, which gyro-orbits would cross
        rho = (np.arange(nmrk) + 0.5) / nmrk
        r, z = rhotheta2rz(
            ascot.data.bfield.active, rho=rho, theta=np.zeros(nmrk)*unyt.rad,
            phi=np.zeros(nmrk)*unyt.rad, time=0.0*unyt.s,
            )
        ascot.data.create_guidingcentermarker(
            species="He4",
            r=r,
            z=z,
            phi=0.0*unyt.deg,
            ekin=3.5e3*unyt.eV,
            pitch=0.9999,
            gyroangle=0.0*unyt.rad,
            weight=1.0/nmrk*unyt.particles/unyt.s,
            )

        run = ascot.simulate(params=parameters)
    else:
        run = ascot.data.active

    bin_width = 1.0 / rho_bins
    edges = np.linspace(0.0, 1.0, rho_bins + 1)
    density = {
        "moment": run.getmoment("density", raw=True).v / bin_width,
        "histogram": np.ravel(run.getdist(0, ("rho",)).histogram.v) / bin_width,
    }

    if plot:
        _, ax = a5plt.subplots()
        ax.hlines(simtime, 0, 1, ls="--", color="black", label="Expected")
        ax.stairs(density["histogram"], edges, label="Histogram")
        ax.stairs(density["moment"], edges, ls=":", label="Moment")
        ax.set_xlabel("rho [1]")
        ax.set_xlim(0, 1)
        ax.legend()
        a5plt.show()

    # The simulation stops on the first step past the mileage limit, so the
    # simulated time may slightly exceed it
    simulated = np.mean(run.getstate("time", state="end").v)
    assert_isclose("Simulated time", simulated, simtime, 1e-2, relative=True)
    assert_isclose(
        "Total density (moment)", np.sum(density["moment"]) * bin_width,
        simtime, 1e-2, relative=True,
        )
    assert_isclose(
        "Total density (moment vs histogram)", np.sum(density["moment"]),
        np.sum(density["histogram"]), 1e-4, relative=True,
        )
    assert_isclose(
        "Density moment vs histogram (max over bins)",
        np.max(np.abs(density["moment"] - density["histogram"])), 0,
        1e-4 * simtime,
        )
    # The markers start where their drift orbits have the smallest rho, so
    # markers in the innermost bin spend a few percent of their time in the next
    # bin while the other bins gain as much as they lose
    assert_isclose(
        "Density moment vs flat profile (max over bins)",
        np.max(np.abs(density["moment"] - simtime)), 0, 2e-2 * simtime,
        )
