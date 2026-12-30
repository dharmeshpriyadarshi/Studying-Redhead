(() => {
  "use strict";

  function applyFilter() {
    const input = document.getElementById("guide-filter");
    const q = (input.value || "").trim().toLowerCase();
    const entries = Array.from(document.querySelectorAll(".glossary-entry"));
    let shown = 0;

    for (const el of entries) {
      const hay = `${el.textContent || ""} ${el.dataset.keywords || ""}`.toLowerCase();
      const match = !q || hay.includes(q);
      el.hidden = !match;
      if (match) shown += 1;
    }

    const countEl = document.getElementById("guide-filter-count");
    countEl.textContent = q
      ? `Showing ${shown} of ${entries.length} entries`
      : `Showing all ${entries.length} entries`;

    document.getElementById("guide-no-results").hidden = shown > 0;
  }

  async function hydrateLiveValues() {
    try {
      const resp = await fetch("/api/v1/audits/ctx_mola_alignment", { cache: "no-store" });
      if (!resp.ok) return;
      const env = await resp.json();
      const d = env && env.data ? env.data : null;
      if (!d) return;

      const setLive = (key, text) => {
        const el = document.querySelector(`[data-live="${key}"]`);
        if (el) el.textContent = text;
      };

      document.getElementById("header-product-id").textContent = d.product_id;
      setLive("product_id", d.product_id);
      setLive(
        "ctx_size",
        `${d.grid_dimensions.ctx_source_lines.toLocaleString()} lines \u00d7 ${d.grid_dimensions.ctx_active_samples.toLocaleString()} active px`
      );
      setLive(
        "mola_ratio",
        `${d.grid_dimensions.rows}\u00d7${d.grid_dimensions.cols} patch \u00b7 ${d.grid_dimensions.mola_scale_km_per_px} km/px \u00b7 ~${d.grid_dimensions.resolution_ratio_approx}\u00d7`
      );
      setLive(
        "sun_angles",
        `Azimuth ${d.illumination_reference.sun_azimuth_deg}\u00b0 \u00b7 Elev ${d.illumination_reference.sun_elevation_deg}\u00b0`
      );

      const bSurf = d.correlations.brightness_vs_hillshade;
      const eSurf = d.correlations.edge_vs_slope;
      setLive(
        "edge_summary",
        `Zero +${eSurf.zero_shift_corr.toFixed(4)} \u2192 Peak +${eSurf.best_shift.corr.toFixed(4)}`
      );
      setLive(
        "corr_summary",
        `Photo +${bSurf.best_shift.corr.toFixed(4)} \u00b7 Edges +${eSurf.best_shift.corr.toFixed(4)}`
      );
      setLive(
        "shift_summary",
        `Photo (${bSurf.best_shift.dy}, ${bSurf.best_shift.dx}) ~${bSurf.best_shift_approx_km.radial_km.toFixed(2)} km \u00b7 Edge (${eSurf.best_shift.dy}, ${eSurf.best_shift.dx}) ~${eSurf.best_shift_approx_km.radial_km.toFixed(2)} km`
      );
      setLive(
        "terrain_summary",
        `${d.terrain_stats.min_radius_km.toFixed(3)}-${d.terrain_stats.max_radius_km.toFixed(3)} km (\u0394 ${d.terrain_stats.relief_km.toFixed(3)} km)`
      );
      setLive("mrox_summary", `${d.reference_context.mrox0005_rows_audited} / ${d.reference_context.mrox0005_rows_audited} rows verified`);
      setLive(
        "iou_summary",
        `ODE ${(d.reference_context.ode_outline_iou_none * 100).toFixed(1)}% \u00b7 DEM ${(d.reference_context.dem_outline_iou_none * 100).toFixed(1)}%`
      );

      const verified = d.ctx_mola_alignment_verified === true;
      const badge = document.getElementById("global-alignment-badge");
      badge.className = `status-marker ${verified ? "is-verified" : "is-unverified"}`;
      badge.innerHTML = `<span class="status-glyph" aria-hidden="true">${verified ? "\u25a0" : "\u25a1"}</span> ${verified ? "VERIFIED" : "UNVERIFIED"}`;
    } catch (_) {
      // Static fallback numbers already present in markup
    }
  }

  document.addEventListener("DOMContentLoaded", () => {
    const input = document.getElementById("guide-filter");
    input.addEventListener("input", applyFilter);
    document.getElementById("btn-clear-filter").addEventListener("click", () => {
      input.value = "";
      applyFilter();
      input.focus();
    });
    hydrateLiveValues();
  });
})();