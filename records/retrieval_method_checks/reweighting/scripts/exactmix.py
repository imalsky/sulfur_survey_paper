"""Replace the engine's transmission mixing by the exact random-overlap product of the gases' chord transmissions (scratch test only)."""
import jax, jax.numpy as jnp
from exojax.rt.chord import chord_geometric_matrix, chord_geometric_matrix_lower
from vulcan_forward import exojax_rt as X, _rt_opacity as O
from vulcan_forward._rt_geometry import _anchor_to_grid_bottom, _gravity_profile_invsq
calls = []
def depth_r(self, vmr, vmr_h2, T, mu, lnR0, vmr_he=None, cloud=None, wo_mols=None, lnM=0.0, deck=None, aerosol=None):
    if wo_mols: raise ValueError("no leave-one-out here")
    calls.append(1)
    art = self.art; pack, mols, mm, cia, cia_he = self.opacities
    Rb, gb = _anchor_to_grid_bottom(self.lnp_art, T, mu, self.Rp_ref*jnp.exp(lnR0), self.g_ref*jnp.exp(lnM-2*lnR0), self.p_ref_bar)
    g = _gravity_profile_invsq(art, T, mu, Rb, gb); P = jnp.asarray(art.pressure)
    ok = O._column_ok(T, mu, {**{k: vmr[k] for k in mols}, "H2": vmr_h2, "He": vmr_he})
    cont = jnp.where(ok, O._ckd_continuum(art, pack, cia, cia_he, vmr_h2, vmr_he, T, mu, g, cloud, self.rayleigh_xs, deck, aerosol), jnp.nan)
    h, r = art.atmosphere_height(T, mu, Rb, gb)
    Ms = (chord_geometric_matrix(h, r), chord_geometric_matrix_lower(h, r))
    tau = [M @ cont for M in Ms]
    for k in mols:
        dt = O._ckd_dt_one(art, pack, k, mm, vmr[k], T, mu, g, P)
        for i, M in enumerate(Ms):
            c = jnp.einsum('rl,lgb->rgb', M, dt)
            tau[i] = tau[i] - jax.scipy.special.logsumexp(-c, axis=1, b=pack.gw[None, :, None])
    if art.integration != "simpson": raise ValueError(art.integration)
    return art.integration_dict["simpson"](tau[0], tau[1], r, h) * (Rb/self.rstar_cm)**2
def install(): X._Transmission.transmission_depth_r = depth_r
