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

  function heatmapColor(val, domainAbs) {
    const clamped = Math.max(-domainAbs, Math.min(domainAbs, val));
    const norm = clamped / domainAbs;
    const base = [26, 23, 22];
    if (norm < 0) {
      const u = -norm;
      const target = [58, 96, 134];
      return `rgb(${Math.round(base[0] + (target[0] - base[0]) * u)}, ${Math.round(base[1] + (target[1] - base[1]) * u)}, ${Math.round(base[2] + (target[2] - base[2]) * u)})`;
    }
    if (norm < 0.65) {
      const u = norm / 0.65;
      const mid = [229, 162, 60];
      return `rgb(${Math.round(base[0] + (mid[0] - base[0]) * u)}, ${Math.round(base[1] + (mid[1] - base[1]) * u)}, ${Math.round(base[2] + (mid[2] - base[2]) * u)})`;
    }
    const u = (norm - 0.65) / 0.35;
    const mid = [229, 162, 60];
    const peak = [252, 222, 156];
    return `rgb(${Math.round(mid[0] + (peak[0] - mid[0]) * u)}, ${Math.round(mid[1] + (peak[1] - mid[1]) * u)}, ${Math.round(mid[2] + (peak[2] - mid[2]) * u)})`;
  }

  function renderMiniHeatmap(d) {
    const canvas = document.getElementById("hero-heatmap-canvas");
    if (!canvas || !d || !d.correlations || !d.correlations.edge_vs_slope) return;
    const surf = d.correlations.edge_vs_slope;
    const n = surf.shifts.length;
    const size = 128;
    const dpr = window.devicePixelRatio || 1;
    canvas.style.width = `${size}px`;
    canvas.style.height = `${size}px`;
    canvas.width = Math.round(size * dpr);
    canvas.height = Math.round(size * dpr);

    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    let maxAbs = 0.28;
    for (const row of surf.grid) {
      for (const v of row) {
        if (Math.abs(v) > maxAbs) maxAbs = Math.abs(v);
      }
    }
    const domain = Math.ceil(maxAbs * 20) / 20;
    const cell = size / n;

    for (let ry = 0; ry < n; ry += 1) {
      for (let cx = 0; cx < n; cx += 1) {
        ctx.fillStyle = heatmapColor(surf.grid[ry][cx], domain);
        ctx.fillRect(cx * cell, ry * cell, Math.ceil(cell), Math.ceil(cell));
      }
    }

    const zIdx = surf.shifts.indexOf(0);
    if (zIdx >= 0) {
      const zc = (zIdx + 0.5) * cell;
      ctx.strokeStyle = "rgba(244, 236, 228, 0.35)";
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(zc, 0);
      ctx.lineTo(zc, size);
      ctx.moveTo(0, zc);
      ctx.lineTo(size, zc);
      ctx.stroke();
    }

    const pY = surf.shifts.indexOf(surf.best_shift.dy);
    const pX = surf.shifts.indexOf(surf.best_shift.dx);
    if (pY >= 0 && pX >= 0) {
      ctx.strokeStyle = "#0d0c0c";
      ctx.lineWidth = 2.5;
      ctx.strokeRect(pX * cell + 0.5, pY * cell + 0.5, cell - 1, cell - 1);
      ctx.strokeStyle = "#f4ece4";
      ctx.lineWidth = 1.25;
      ctx.strokeRect(pX * cell + 0.5, pY * cell + 0.5, cell - 1, cell - 1);
    }

    const cap = document.getElementById("hero-hm-cap");
    if (cap) {
      cap.textContent = `Edge peak (${surf.best_shift.dy}, ${surf.best_shift.dx}) \u00b7 +${surf.best_shift.corr.toFixed(4)}`;
    }
  }

  function escapeHtml(str) {
    return String(str ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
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
    const availW = Math.max(260, wrap.clientWidth || 540);
    const gap = 6;
    const paneW = Math.floor((availW - gap) / 2);
    const aspect = state.cols / state.rows;
    const paneH = Math.min(360, Math.round(paneW / aspect));
    const imgW = Math.round(paneH * aspect);
    const totalW = availW;

    const dpr = window.devicePixelRatio || 1;
    canvas.style.width = `${totalW}px`;
    canvas.style.height = `${paneH}px`;
    canvas.width = Math.round(totalW * dpr);
    canvas.height = Math.round(paneH * dpr);

    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#0b0a0a";
    ctx.fillRect(0, 0, totalW, paneH);

    const edge = state.data.correlations.edge_vs_slope;
    const dy = state.useBestShift ? edge.best_shift.dy : 0;
    const dx = state.useBestShift ? edge.best_shift.dx : 0;

    const leftX = Math.round((paneW - imgW) / 2);
    const rightX = Math.round(paneW + gap + (paneW - imgW) / 2);
    const cellW = imgW / state.cols;
    const cellH = paneH / state.rows;

    ctx.save();
    ctx.beginPath();
    ctx.rect(leftX, 0, imgW, paneH);
    ctx.clip();
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(state.ctxCanvas, leftX + (-dx) * cellW, dy * cellH, imgW, paneH);
    if (state.useBestShift) {
      ctx.strokeStyle = "#e5a23c";
      ctx.setLineDash([4, 3]);
      ctx.lineWidth = 1.5;
      ctx.strokeRect(leftX + (-dx) * cellW + 0.5, dy * cellH + 0.5, imgW - 1, paneH - 1);
    }
    ctx.restore();

    ctx.fillStyle = "rgba(235, 198, 168, 0.18)";
    ctx.fillRect(paneW, 0, gap, paneH);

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
    const b = d.bounds_east_north;
    const midLat = ((b.south_lat_deg + b.north_lat_deg) / 2).toFixed(2);
    const midLon = ((b.west_lon_deg + b.east_lon_deg) / 2).toFixed(2);
    document.getElementById("reticle-product").textContent = d.product_id;
    document.getElementById("reticle-coords").textContent = `(${midLat}\u00b0N, ${midLon}\u00b0E)`;

    const demIouPct = (d.reference_context.dem_outline_iou_none * 100).toFixed(2);
    const demIouShort = (d.reference_context.dem_outline_iou_none * 100).toFixed(1);
    const edgeKm = d.correlations.edge_vs_slope.best_shift_approx_km.radial_km;

    document.getElementById("hero-drift-km").textContent = `${edgeKm.toFixed(1)} kilometers`;
    document.getElementById("brief-iou-text").textContent = `${demIouShort}%`;
    document.getElementById("fact-ratio").textContent = `${d.grid_dimensions.resolution_ratio_approx}\u00d7`;
    document.getElementById("fact-relief").textContent = `${d.terrain_stats.relief_km.toFixed(3)} km`;
    document.getElementById("fact-iou").textContent = `${demIouPct}%`;
    document.getElementById("fact-iou-cap").textContent = `Catalog area overlap: ${demIouShort}%`;
    document.getElementById("fact-bounds").textContent =
      `${b.south_lat_deg.toFixed(2)}\u00b0\u2013${b.north_lat_deg.toFixed(2)}\u00b0N, ${b.west_lon_deg.toFixed(2)}\u00b0\u2013${b.east_lon_deg.toFixed(2)}\u00b0E`;
    document.getElementById("bar-coords").textContent =
      `${b.south_lat_deg.toFixed(2)}\u00b0N \u2013 ${b.north_lat_deg.toFixed(2)}\u00b0N, ${b.west_lon_deg.toFixed(2)}\u00b0E \u2013 ${b.east_lon_deg.toFixed(2)}\u00b0E`;
    document.getElementById("bar-shift").textContent = `~${edgeKm.toFixed(2)} km`;

    const ledger = d.verification_ledger || [];
    const pickIds = [
      "edr_integrity_verified",
      "orientation_unrotated_confirmed",
      "ctx_mola_alignment_verified",
      "isis_execution_verified",
      "scientific_processing_approved",
    ];
    const items = pickIds
      .map((id) => ledger.find((x) => x.id === id))
      .filter(Boolean);
    if (items.length > 0) {
      document.getElementById("hero-mini-ledger").innerHTML = items.map((item) => `
        <li class="mini-row">
          <span class="ledger-flag ${item.verified ? "is-true" : "is-false"}">${item.verified ? "TRUE" : "FALSE"}</span>
          <span>${escapeHtml(item.label)}</span>
        </li>
      `).join("");
    }

    const verified = d.ctx_mola_alignment_verified === true;
    const badge = document.getElementById("global-alignment-badge");
    badge.className = `status-tag mono ${verified ? "status-ok" : "status-unverified"}`;
    badge.innerHTML = `<span class="dot" aria-hidden="true"></span>${verified ? "ALIGNMENT VERIFIED" : "ALIGNMENT UNVERIFIED"}`;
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
      renderMiniHeatmap(d);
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