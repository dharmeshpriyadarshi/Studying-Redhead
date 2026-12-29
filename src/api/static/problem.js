(() => {
  "use strict";

  const state = {
    data: null,
    rows: 0,
    cols: 0,
    ctxCanvas: null,
    hillCanvas: null,
    useBestShift: false,
  };

  function decodeBase64Bytes(b64) {
    const bin = atob(b64);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i += 1) {
      out[i] = bin.charCodeAt(i);
    }
    return out;
  }

  function buildGrayCanvas(bytes, rows, cols) {
    const c = document.createElement("canvas");
    c.width = cols;
    c.height = rows;
    const ctx = c.getContext("2d");
    const img = ctx.createImageData(cols, rows);
    const d = img.data;
    for (let r = 0; r < rows; r += 1) {
      const cy = rows - 1 - r;
      for (let col = 0; col < cols; col += 1) {
        const v = bytes[r * cols + col];
        const p = (cy * cols + col) * 4;
        d[p] = v;
        d[p + 1] = v;
        d[p + 2] = v;
        d[p + 3] = 255;
      }
    }
    ctx.putImageData(img, 0, 0);
    return c;
  }

  function setPreviewState(mode, msg) {
    document.getElementById("brief-loading").hidden = mode !== "loading";
    document.getElementById("brief-error").hidden = mode !== "error";
    document.getElementById("brief-empty").hidden = mode !== "empty";
    document.getElementById("brief-canvas-wrap").hidden = mode !== "ready";
    if (mode === "error" && msg) {
      document.getElementById("brief-error-msg").textContent = msg;
    }
  }

  function renderPreview() {
    if (!state.data) return;
    const canvas = document.getElementById("brief-preview-canvas");
    const wrap = document.getElementById("brief-canvas-wrap");
    const availW = Math.max(260, wrap.clientWidth || 520);
    const gap = 6;
    const paneW = Math.floor((availW - gap) / 2);
    const aspect = state.cols / state.rows;
    const paneH = Math.min(340, Math.round(paneW / aspect));
    const imgW = Math.round(paneH * aspect);
    const totalW = availW;

    const dpr = window.devicePixelRatio || 1;
    canvas.style.width = `${totalW}px`;
    canvas.style.height = `${paneH}px`;
    canvas.width = Math.round(totalW * dpr);
    canvas.height = Math.round(paneH * dpr);

    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#0a0d0f";
    ctx.fillRect(0, 0, totalW, paneH);

    const edge = state.data.correlations.edge_vs_slope;
    const dy = state.useBestShift ? edge.best_shift.dy : 0;
    const dx = state.useBestShift ? edge.best_shift.dx : 0;

    const leftX = Math.round((paneW - imgW) / 2);
    const rightX = Math.round(paneW + gap + (paneW - imgW) / 2);
    const cellW = imgW / state.cols;
    const cellH = paneH / state.rows;

    // Left: CTX photo (shifted when best edge nudge is active)
    ctx.save();
    ctx.beginPath();
    ctx.rect(leftX, 0, imgW, paneH);
    ctx.clip();
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(state.ctxCanvas, leftX + (-dx) * cellW, dy * cellH, imgW, paneH);
    if (state.useBestShift) {
      ctx.strokeStyle = "#d97736";
      ctx.setLineDash([4, 3]);
      ctx.lineWidth = 1.5;
      ctx.strokeRect(leftX + (-dx) * cellW + 0.5, dy * cellH + 0.5, imgW - 1, paneH - 1);
    }
    ctx.restore();

    // Divider
    ctx.fillStyle = "#252d36";
    ctx.fillRect(paneW, 0, gap, paneH);

    // Right: MOLA 3D hillshade
    ctx.save();
    ctx.beginPath();
    ctx.rect(rightX, 0, imgW, paneH);
    ctx.clip();
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(state.hillCanvas, rightX, 0, imgW, paneH);
    ctx.restore();

    const cap = document.getElementById("brief-shift-caption");
    if (state.useBestShift) {
      cap.textContent = `Shift: (${dy}, ${dx}) \u00b7 edge corr +${edge.best_shift.corr.toFixed(4)} (~${edge.best_shift_approx_km.radial_km.toFixed(2)} km)`;
    } else {
      cap.textContent = `Shift: (0, 0) \u00b7 edge corr +${edge.zero_shift_corr.toFixed(4)}`;
    }
  }

  function hydrateFacts(d) {
    document.getElementById("header-product-id").textContent = d.product_id;
    const demIou = (d.reference_context.dem_outline_iou_none * 100).toFixed(1);
    document.getElementById("brief-iou-text").textContent = `${demIou}%`;

    const edgeKm = d.correlations.edge_vs_slope.best_shift_approx_km.radial_km;
    const photoKm = d.correlations.brightness_vs_hillshade.best_shift_approx_km.radial_km;
    document.getElementById("brief-offset-text").textContent =
      `~${edgeKm.toFixed(1)} to ${photoKm.toFixed(1)} kilometers`;

    document.getElementById("fact-ratio").textContent =
      `~${d.grid_dimensions.resolution_ratio_approx}\u00d7 (5.6 m vs. ${Math.round(d.grid_dimensions.mola_scale_km_per_px * 1000)} m/px)`;
    document.getElementById("fact-relief").textContent =
      `${d.terrain_stats.relief_km.toFixed(3)} km (hills to valleys)`;
    document.getElementById("fact-edge").textContent =
      `+${d.correlations.edge_vs_slope.zero_shift_corr.toFixed(4)} \u2192 +${d.correlations.edge_vs_slope.best_shift.corr.toFixed(4)}`;
    document.getElementById("fact-status").textContent =
      d.ctx_mola_alignment_verified ? "Verified (true)" : "Unverified (false)";

    const verified = d.ctx_mola_alignment_verified === true;
    const badge = document.getElementById("global-alignment-badge");
    badge.className = `status-tag ${verified ? "status-ok" : "status-unverified"}`;
    badge.innerHTML = `<span class="dot" aria-hidden="true"></span>${verified ? "Alignment verified" : "Alignment unverified"}`;
  }

  async function loadBriefData() {
    setPreviewState("loading");
    try {
      const resp = await fetch("/api/v1/audits/ctx_mola_alignment", { cache: "no-store" });
      if (resp.status === 404) {
        setPreviewState("empty");
        return;
      }
      if (!resp.ok) {
        throw new Error(`HTTP ${resp.status} while reading /api/v1/audits/ctx_mola_alignment`);
      }
      const env = await resp.json();
      const d = env && env.data ? env.data : null;
      if (!d || !d.layers_u8_b64 || !d.grid_dimensions) {
        setPreviewState("empty");
        return;
      }
      state.data = d;
      state.rows = d.grid_dimensions.rows;
      state.cols = d.grid_dimensions.cols;
      state.ctxCanvas = buildGrayCanvas(decodeBase64Bytes(d.layers_u8_b64.ctx_brightness), state.rows, state.cols);
      state.hillCanvas = buildGrayCanvas(decodeBase64Bytes(d.layers_u8_b64.mola_hillshade), state.rows, state.cols);

      hydrateFacts(d);
      setPreviewState("ready");
      renderPreview();
    } catch (err) {
      setPreviewState("error", err && err.message ? err.message : "Unable to load live preview.");
    }
  }

  document.addEventListener("DOMContentLoaded", () => {
    const btnZero = document.getElementById("brief-btn-zero");
    const btnBest = document.getElementById("brief-btn-best");

    btnZero.addEventListener("click", () => {
      state.useBestShift = false;
      btnZero.classList.add("active");
      btnZero.setAttribute("aria-pressed", "true");
      btnBest.classList.remove("active");
      btnBest.setAttribute("aria-pressed", "false");
      renderPreview();
    });

    btnBest.addEventListener("click", () => {
      state.useBestShift = true;
      btnBest.classList.add("active");
      btnBest.setAttribute("aria-pressed", "true");
      btnZero.classList.remove("active");
      btnZero.setAttribute("aria-pressed", "false");
      renderPreview();
    });

    document.getElementById("brief-retry").addEventListener("click", loadBriefData);
    window.addEventListener("resize", renderPreview);
    loadBriefData();
  });
})();