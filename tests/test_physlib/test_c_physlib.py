# Tests the formulas defined in physlib.h apart from the collision coefficients

import ctypes

import numpy as np

from a5py.engine.functions import LIBASCOT, init_fun
from conftest import REAL_CTYPE, REAL_DTYPE, PTR_REAL


init_fun(
    "ascot_eval_physlib",
    PTR_REAL,  # input array
    PTR_REAL,  # output array
)

_eval_physlib = LIBASCOT.ascot_eval_physlib


def eval_physlib(inputs):
    inputs = np.ascontiguousarray(inputs, dtype=REAL_DTYPE)
    outputs = np.zeros(30, dtype=REAL_DTYPE)

    if inputs.shape != (24,):
        raise ValueError(f"Expected 24 inputs, got shape {inputs.shape}")

    _eval_physlib(inputs, outputs)
    return outputs


def test_physlib_output_shape_and_finiteness():
    # A non-singular set of inputs for exercising the evaluator.
    m = 1.67262192369e-27
    q = 1.602176634e-19
    c = 299792458.0
    B = 2.0
    gamma = 1.2
    p = m * c * np.sqrt(gamma**2 - 1.0)
    xi = 0.6
    ppar = p * xi
    mu = p**2 * (1.0 - xi**2) / (2.0 * B * m)
    v = p / (m * gamma)
    vpar = v * xi
    gyrof = q * B / (m * gamma)

    inputs = [
        m, q, v, gamma, p, mu, vpar, ppar, xi,
        B, 1.5, 0.8, 0.1, 1.2, (gamma - 1.0) * m * c**2,
        gyrof,
        1.0, 0.5, 0.2,       # p vector
        0.1, 0.2, 2.0,       # B vector
        1e-10, 2e-10,        # Dpara, Dperp
    ]

    result = eval_physlib(inputs)

    assert result.shape == (30,)
    assert np.all(np.isfinite(result))


# Output indices returned by ascot_eval_physlib.
OUTPUT_INDEX = {
    "gamma_vnorm": 0,
    "vnorm_gamma": 1,
    "gamma_pnorm": 2,
    "pnorm_gamma": 3,
    "gamma_vpar": 4,
    "gamma_ppar": 5,
    "Ekin_gamma": 6,
    "gamma_Ekin": 7,
    "Ekin_pnorm": 8,
    "Ekin_ppar": 9,
    "vnorm_pnorm": 10,
    "pnorm_vnorm": 11,
    "gc_ppar": 12,
    "gc_mu": 13,
    "gc_p": 14,
    "gc_xi": 15,
    "gyrolength_p": 16,
    "gyrolength_mu": 17,
    "gyrofreq_pnorm": 18,
    "gyrofreq_ppar": 19,
    "ptoroid_fo": 20,
    "ptoroid_gc": 21,
    "vperp_gc": 22,
    "pperp_gc": 23,
    "ppar_Ekin": 24,
    "vperp_mu": 25,
    "ppar_mu": 26,
    "ppar_pphi": 27,
    "ald_force_chartime": 28,
    "DX": 29,
}


def test_physlib_output_count():
    assert len(OUTPUT_INDEX) == 30
    assert sorted(OUTPUT_INDEX.values()) == list(range(30))


import pytest
import mpmath as mp
mp.mp.dps = 100

@pytest.mark.parametrize("output_name", OUTPUT_INDEX.keys())
@pytest.mark.parametrize(
    "case_index, gamma",
    [
        (0, 1.2),              # athletic proton
        (1, 1.0000000001066),  # 0.1 eV proton (ionosphere thermal ion)
        (2, 1.00010658),       # approximately 100 keV proton (e.g. NBI)
        (3, 10.0),             # Relatively fast proton (pun intended)
    ],
    ids=["gamma-1.2", "0.1-eV", "100-keV", "gamma=10"],
)
def test_physlib_reference_values(output_name, case_index, gamma):

    reference_values = [
        {
            "gamma_vnorm": mp.mpf("1.2"),
            "vnorm_gamma": mp.mpf("165716516.36073000238983246827186198292039516131098"),
            "gamma_pnorm": mp.mpf("1.2"),
            "pnorm_gamma": mp.mpf("3.3261729450841068185427562293446886967787683229644e-19"),
            "gamma_vpar": mp.mpf("1.2"),
            "gamma_ppar": mp.mpf("1.2"),
            "Ekin_gamma": mp.mpf("0.00000000003006555236032624818381467516"),
            "gamma_Ekin": mp.mpf("1.2"),
            "Ekin_pnorm": mp.mpf("0.00000000003006555236032624818381467516"),
            "Ekin_ppar": mp.mpf("0.00000000003006555236032624818381467516"),
            "vnorm_pnorm": mp.mpf("165716516.36073000238983246827186198292039516131098"),
            "pnorm_vnorm": mp.mpf("3.3261729450841068185427562293446886967787683229644e-19"),
            "gc_ppar": mp.mpf("1.9957037670504640911256537376068132180672609937786e-19"),
            "gc_mu": mp.mpf("0.00000000001058307443083483936070276565632"),
            "gc_p": mp.mpf("3.3261729450841068185427562293446886967787683229644e-19"),
            "gc_xi": mp.mpf("0.6"),
            "gyrolength_p": mp.mpf("0.83041354479873330084846468416158132456668153430688"),
            "gyrolength_mu": mp.mpf("0.83041354479873330084846468416158132456668153430688"),
            "gyrofreq_pnorm": mp.mpf("159647219.05001642370703971100839914826658798529545"),
            "gyrofreq_ppar": mp.mpf("159647219.05001642370703971100839914826658798529545"),
            "ptoroid_fo": mp.mpf("2.602176634e-19"),
            "ptoroid_gc": mp.mpf("2.7995988942302784546753922425640879308403565962672e-19"),
            "vperp_gc": mp.mpf("132573213.08858400191186597461748958633631612904878"),
            "pperp_gc": mp.mpf("2.6609383560672854548342049834757509574230146583715e-19"),
            "ppar_Ekin": mp.mpf("1.9957037670504640911256537376068132180672609937786e-19"),
            "vperp_mu": mp.mpf("132573213.08858400191186597461748958633631612904878"),
            "ppar_mu": mp.mpf("1.9957037670504640911256537376068132180672609937786e-19"),
            "ppar_pphi": mp.mpf("-1.0036277233333333333333333333333333333333333333333e-19"),
            "ald_force_chartime": mp.mpf("0.00000000010437944938651806360071184111707097366077583760139"),
            "DX": mp.mpf("6.5915350552356219311189714140652230167167568363388e-22"),
        },
        {
            "gamma_vnorm": mp.mpf("1.0000000001066"),
            "vnorm_gamma": mp.mpf("4377.3805417858103515921876830769162707596906424473"),
            "gamma_pnorm": mp.mpf("1.0000000001066"),
            "pnorm_gamma": mp.mpf("7.3217026731983300675413129890217034485646804909124e-24"),
            "gamma_vpar": mp.mpf("1.0000000001066"),
            "gamma_ppar": mp.mpf("1.0000000001066"),
            "Ekin_gamma": mp.mpf("1.602493940805389028197322186028e-20"),
            "gamma_Ekin": mp.mpf("1.0000000001066"),
            "Ekin_pnorm": mp.mpf("1.602493940805389028197322186028e-20"),
            "Ekin_ppar": mp.mpf("1.602493940805389028197322186028e-20"),
            "vnorm_pnorm": mp.mpf("4377.3805417858103515921876830769162707596906424473"),
            "pnorm_vnorm": mp.mpf("7.3217026731983300675413129890217034485646804909124e-24"),
            "gc_ppar": mp.mpf("4.3930216039189980405247877934130220691388082945474e-24"),
            "gc_mu": mp.mpf("5.12798061085056625677519814793893527204893568e-21"),
            "gc_p": mp.mpf("7.3217026731983300675413129890217034485646804909124e-24"),
            "gc_xi": mp.mpf("0.6"),
            "gyrolength_p": mp.mpf("0.000018279389470108400214108510058377754243455482801436"),
            "gyrolength_mu": mp.mpf("0.000018279389470108400214108510058377754243455482801436"),
            "gyrofreq_pnorm": mp.mpf("191576662.83959763618974654519225199620241151955936"),
            "gyrofreq_ppar": mp.mpf("191576662.83959763618974654519225199620241151955936"),
            "ptoroid_fo": mp.mpf("2.602176634e-19"),
            "ptoroid_gc": mp.mpf("1.6022029921296235139882431487267604781324148328498e-19"),
            "vperp_gc": mp.mpf("3501.9044334286482812737501464615330166077525139578"),
            "pperp_gc": mp.mpf("5.8573621385586640540330503912173627588517443927299e-24"),
            "ppar_Ekin": mp.mpf("4.3930216039189980405247877934130220691388082945474e-24"),
            "vperp_mu": mp.mpf("3501.9044334286482812737501464615330166077525139578"),
            "ppar_mu": mp.mpf("4.3930216039189980405247877934130220691388082945474e-24"),
            "ppar_pphi": mp.mpf("-1.0036277233333333333333333333333333333333333333333e-19"),
            "ald_force_chartime": mp.mpf("0.00000000012525533925046945715675416520757517438180349153257"),
            "DX": mp.mpf("4.5774549004450952812292425790778201570465615849339e-22"),
        },
        {
            "gamma_vnorm": mp.mpf("1.00010658"),
            "vnorm_gamma": mp.mpf("4376620.0494440773627517239333137059478954612690873"),
            "gamma_pnorm": mp.mpf("1.00010658"),
            "pnorm_gamma": mp.mpf("7.3212108677518803006899528528807052000934561686113e-21"),
            "gamma_vpar": mp.mpf("1.00010658"),
            "gamma_ppar": mp.mpf("1.00010658"),
            "Ekin_gamma": mp.mpf("0.000000000000016021932852817857657154840392764"),
            "gamma_Ekin": mp.mpf("1.00010658"),
            "Ekin_pnorm": mp.mpf("0.000000000000016021932852817857657154840392764"),
            "Ekin_ppar": mp.mpf("0.000000000000016021932852817857657154840392764"),
            "vnorm_pnorm": mp.mpf("4376620.0494440773627517239333137059478954612690873"),
            "pnorm_vnorm": mp.mpf("7.3212108677518803006899528528807052000934561686113e-21"),
            "gc_ppar": mp.mpf("4.3927265206511281804139717117284231200560737011668e-21"),
            "gc_mu": mp.mpf("0.0000000000000051272917317182669826526048557467297259392"),
            "gc_p": mp.mpf("7.3212108677518803006899528528807052000934561686113e-21"),
            "gc_xi": mp.mpf("0.6"),
            "gyrolength_p": mp.mpf("0.018278161626845646035529320677586926286664235969906"),
            "gyrolength_mu": mp.mpf("0.018278161626845646035529320677586926286664235969906"),
            "gyrofreq_pnorm": mp.mpf("191556246.7952362721665601412302266603624441530567"),
            "gyrofreq_ppar": mp.mpf("191556246.7952362721665601412302266603624441530567"),
            "ptoroid_fo": mp.mpf("2.602176634e-19"),
            "ptoroid_gc": mp.mpf("1.628532993123906769082483830270370538720336442207e-19"),
            "vperp_gc": mp.mpf("3501296.0395552618902013791466509647583163690152698"),
            "pperp_gc": mp.mpf("5.856968694201504240551962282304564160074764934889e-21"),
            "ppar_Ekin": mp.mpf("4.3927265206511281804139717117284231200560737011668e-21"),
            "vperp_mu": mp.mpf("3501296.0395552618902013791466509647583163690152698"),
            "ppar_mu": mp.mpf("4.3927265206511281804139717117284231200560737011668e-21"),
            "ppar_pphi": mp.mpf("-1.0036277233333333333333333333333333333333333333333e-19"),
            "ald_force_chartime": mp.mpf("0.00000000012524199097242383538847850530139014623114568961407"),
            "DX": mp.mpf("4.5784306817522197081261181166198785521868037216763e-22"),
        },
        {
            "gamma_vnorm": mp.mpf("10.0"),
            "vnorm_gamma": mp.mpf("298289729.44931400430169844288935156925671129035976"),
            "gamma_pnorm": mp.mpf("10.0"),
            "pnorm_gamma": mp.mpf("4.9892594176261602278141343440170330451681524844466e-18"),
            "gamma_vpar": mp.mpf("10.0"),
            "gamma_ppar": mp.mpf("10.0"),
            "Ekin_gamma": mp.mpf("0.0000000013529498562146811682716603822"),
            "gamma_Ekin": mp.mpf("10.0"),
            "Ekin_pnorm": mp.mpf("0.0000000013529498562146811682716603822"),
            "Ekin_ppar": mp.mpf("0.0000000013529498562146811682716603822"),
            "vnorm_pnorm": mp.mpf("298289729.44931400430169844288935156925671129035976"),
            "pnorm_vnorm": mp.mpf("4.9892594176261602278141343440170330451681524844466e-18"),
            "gc_ppar": mp.mpf("2.9935556505756961366884806064102198271008914906679e-18"),
            "gc_mu": mp.mpf("0.000000002381191746937838856158122272672"),
            "gc_p": mp.mpf("4.9892594176261602278141343440170330451681524844466e-18"),
            "gc_xi": mp.mpf("0.6"),
            "gyrolength_p": mp.mpf("12.456203171980999512726970262423719868500223014603"),
            "gyrolength_mu": mp.mpf("12.456203171980999512726970262423719868500223014603"),
            "gyrofreq_pnorm": mp.mpf("19157666.286001970844844765321007897791990558235454"),
            "gyrofreq_ppar": mp.mpf("19157666.286001970844844765321007897791990558235454"),
            "ptoroid_fo": mp.mpf("2.602176634e-19"),
            "ptoroid_gc": mp.mpf("1.9563510537454176820130883638461318962605348944008e-18"),
            "vperp_gc": mp.mpf("238631783.55945120344135875431148125540536903228781"),
            "pperp_gc": mp.mpf("3.9914075341009281822513074752136264361345219875573e-18"),
            "ppar_Ekin": mp.mpf("2.9935556505756961366884806064102198271008914906679e-18"),
            "vperp_mu": mp.mpf("238631783.55945120344135875431148125540536903228781"),
            "ppar_mu": mp.mpf("2.9935556505756961366884806064102198271008914906679e-18"),
            "ppar_pphi": mp.mpf("-1.0036277233333333333333333333333333333333333333333e-19"),
            "ald_force_chartime": mp.mpf("0.000000000012525533926382167632085420934048516839293100512167"),
            "DX": mp.mpf("4.5774548994691818966103968153230715393866366919019e-20"),
        },
    ]
    tolerance = [mp.mpf("2e-15"), # gamma=1.2
                 mp.mpf("4e-6"),  # gamma=1.0000000001066 (0.1 eV case)
                 mp.mpf("4e-12"), # 100keV proton
                 mp.mpf("2e-15"), # gamma=10
                 ]

    if output_name not in reference_values[case_index]:
        pytest.skip(
            f"No reference value supplied for {output_name} "
            f"(case {case_index})"
        )

    m = 1.67262192595e-27
    q = 1.602176634e-19
    c = 299792458.0
    B = 2.0

    p = m * c * np.sqrt(gamma**2 - 1.0)
    xi = 0.6
    ppar = p * xi
    mu = p**2 * (1.0 - xi) * (1.0 + xi) / (2.0 * B * m)
    v = p / (m * gamma)
    vpar = v * xi
    gyrof = q * B / (m * gamma)
    ekin = (gamma - 1.0) * m * c**2

    inputs = [
        m, q, v, gamma, p, mu, vpar, ppar, xi, B,
        1.0, 1e-19, 1.0, 1.2, ekin, gyrof,
        ppar, np.sqrt(p**2 * (1.0 - xi**2)), 0.0,
        B, 0.0, 0.0, 1e-5, 2e-5,
    ]

    result = eval_physlib(inputs)
    actual = mp.mpf(str(result[OUTPUT_INDEX[output_name]]))
    expected = reference_values[case_index][output_name]

    relative_error = abs((actual - expected) / expected)

    assert relative_error < tolerance[case_index], (
        f"{output_name}, case {case_index}: "
        #f"actual={actual}, expected={expected}, "
        f"relative error={mp.nstr(relative_error, 20)}"
    )


def test_physlib_roundtrip_accumulation():
    """
    Check if energy and magnetic moment are conserved after n >> 1 evaluations
    of physlib formulas.
    """

    m = 1.67262192595e-27
    q = 1.602176634e-19
    c = 299792458.0
    B = 2.0

    # Initial conditions
    gamma = 1.2
    xi = 0.6

    p = m * c * np.sqrt(gamma**2 - 1.0)
    ekin = (gamma - 1.0) * m * c**2
    mu = p**2 * (1.0 - xi**2) / (2.0 * B * m)

    ekin_initial = ekin
    mu_initial = mu

    n_iterations = 100000

    for i in range(n_iterations):

        # Construct input vector.
        # Only quantities needed by the selected conversions are relevant.
        gamma_input = 1.0 + ekin / (m * c**2)
        p_input = m * c * np.sqrt(gamma_input**2 - 1.0)
        xi_guess = np.sqrt(1.0 - 2.0 * mu * B * m / p_input**2)

        ppar_input = p_input * xi_guess
        v_input = p_input / (m * gamma_input)
        vpar_input = v_input * xi_guess
        gyrof_input = q * B / (m * gamma_input)

        inputs = [
            m, q, v_input, gamma_input, p_input, mu,
            vpar_input, ppar_input, xi_guess, B,
            1.0, 1e-19, 1.0, 1.2,
            ekin, gyrof_input,
            ppar_input, np.sqrt(p_input**2 * (1.0 - xi_guess**2)), 0.0,
            B, 0.0, 0.0,
            1e-5, 2e-5
        ]

        result = eval_physlib(inputs)

        # Extract quantities calculated by the C implementation.
        gamma = result[OUTPUT_INDEX["gamma_Ekin"]]
        p = result[OUTPUT_INDEX["pnorm_gamma"]]
        xi = result[OUTPUT_INDEX["gc_xi"]]
        ppar = result[OUTPUT_INDEX["gc_ppar"]]

        # Recalculate ekin and mu using C implementations.
        ekin = result[OUTPUT_INDEX["Ekin_pnorm"]]
        mu = result[OUTPUT_INDEX["gc_mu"]]

    ekin_error = abs((ekin - ekin_initial) / ekin_initial)
    mu_error = abs((mu - mu_initial) / mu_initial)

    assert ekin_error < 1e-15, (
        f"Accumulated ekin error after {n_iterations} iterations: "
        f"{ekin_error:.6e}"
    )

    assert mu_error < 1e-15, (
        f"Accumulated mu error after {n_iterations} iterations: "
        f"{mu_error:.6e}"
    )


"""
[mp.mpf("2e-15"), # gamma=1.2
                 mp.mpf("4e-6"),  # gamma=1.0000000001066 (0.1 eV case)
                 mp.mpf("4e-12"), # 100keV proton
                 mp.mpf("2e-15"), # gamma=10

"""


@pytest.mark.parametrize(
    "case, ekin_initial, gamma_initial, tolerance",
    [
        ("gamma=1.2", None, 1.2, 2e-15),                    # use same tolerance or stricter than for test_physlib_reference_values() evaluation above
        ("0.1 eV", 0.1 * 1.602176634e-19, None, 4e-6),      # use same tolerance or stricter than for test_physlib_reference_values() evaluation above
        ("100 keV", 100e3 * 1.602176634e-19, None, 2e-13),  # use same tolerance or stricter than for test_physlib_reference_values() evaluation above
        ("gamma=10", None, 10.0, 1e-15),                    # use same tolerance or stricter than for test_physlib_reference_values() evaluation above
    ],
)
def test_physlib_roundtrip_accumulation(
    case, ekin_initial, gamma_initial, tolerance
):

    m = 1.67262192595e-27
    q = 1.602176634e-19
    c = 299792458.0
    B = 2.0
    xi_initial = 0.6

    if gamma_initial is not None:
        ekin_initial = (gamma_initial - 1.0) * m * c**2
    else:
        gamma_initial = ekin_initial / (m*c*c) + 1.0

    p_initial = np.sqrt(
        ekin_initial * (ekin_initial + 2.0 * m * c**2)
    ) / c

    mu_initial = (
        p_initial**2 * (1.0 - xi_initial**2) / (2.0 * B * m)
    )

    ekin = ekin_initial
    mu = mu_initial
    gamma = gamma_initial

    n_iterations = 100000

    def make_inputs(gamma,mu):
        p = m * c * np.sqrt((gamma - 1.0) * (gamma + 1.0))

        xi = np.sqrt(1.0 - 2.0 * mu * B * m / p**2)

        ppar = p * xi
        v = p / (m * gamma)
        vpar = v * xi
        gyrof = q * B / (m * gamma)

        return [
            m, q, v, gamma, p, mu,
            vpar, ppar, xi, B,
            1.0, 1e-19, 1.0, 1.2,
            ekin, gyrof,
            ppar, np.sqrt(p**2 * (1.0 - xi**2)), 0.0,
            B, 0.0, 0.0,
            1e-5, 2e-5
        ]

    for i in range(n_iterations):

        result = eval_physlib(make_inputs(gamma,mu))
        gamma = result[OUTPUT_INDEX["gamma_Ekin"]]

        # Second call: use the C-calculated gamma to calculate
        # momentum, parallel momentum and magnetic moment.
        result = eval_physlib(make_inputs(gamma,mu))

        ekin = result[OUTPUT_INDEX["Ekin_pnorm"]]
        mu = result[OUTPUT_INDEX["gc_mu"]]

    ekin_error = abs((ekin - ekin_initial) / ekin_initial)
    mu_error = abs((mu - mu_initial) / mu_initial)

    assert ekin_error < tolerance, (
        f"{case}: accumulated ekin error after {n_iterations} "
        f"iterations: {ekin_error:.6e}"
    )

    assert mu_error < tolerance, (
        f"{case}: accumulated mu error after {n_iterations} "
        f"iterations: {mu_error:.6e}"
    )
