(() => {
  "use strict";

  const PAIR_DEFS = {
    brightness_hillshade: {
      baseKey: "mola_hillshade",
      overlayKey: "ctx_brightness",
      baseLabel: "MOLA hillshade (simulated sun)",
      overlayLabel: "CTX brightness preview",
      surfaceHint: "brightness_vs_hillshade",
    },
    edge_slope: {
      baseKey: "mola_edge",
      overlayKey: "ctx_edge",
      baseLabel: "MOLA slope gradient",
      overlayLabel: "CTX edge gradient",
      surfaceHint: "edge_vs_slope",
    },
    brightness_elevation: {
      baseKey: "mola_elevation",
      overlayKey: "ctx_brightness",
      baseLabel: "MOLA radius relief (hypsometric)",
      overlayLabel: "CTX brightness preview",
      surfaceHint: "brightness_vs_hillshade",
    },
    single_ctx: {
      baseKey: "ctx_brightness",
      overlayKey: null,
      baseLabel: "CTX brightness preview (shifted)",
      overlayLabel: "None (single layer)",
      surfaceHint: "brightness_vs_hillshade",
    },
    single_hillshade: {
      baseKey: "mola_hillshade",
      overlayKey: null,
      baseLabel: "MOLA hillshade",
      overlayLabel: "None (single layer)",
      surfaceHint: "brightness_vs_hillshade",
    },
    single_elevation: {
      baseKey: "mola_elevation",
      overlayKey: null,
      baseLabel: "MOLA radius relief (hypsometric)",
      overlayLabel: "None (single layer)",
      surfaceHint: "brightness_vs_hillshade",
    },
  };

  const state = {
    data: null,
    warpedData: null,
    multisceneData: null,
    selectedSceneId: null,
    projection: "unwarped",
    rows: 0,
    cols: 0,
    previewStrideY: 1,
    previewStrideX: 1,
    layersRaw: {},
    layersMask: {},
    layerCanvases: {},
    activeSurfaces: {},
    activeOrientationChecks: [],
    mode: "swipe",
    pair: "brightness_hillshade",
    surface: "brightness_vs_hillshade",
    dx: 0,
    dy: 0,
    swipePos: 0.5,
    blendOpacity: 0.55,
    discrete: true,
    showBounds: false,
    flipShowBase: false,
    cursorCell: null,
    draggingSwipe: false,
    draggingHeatmap: false,
  };

  const els = {};

  function cacheEls() {
    const ids = [
      "header-product-id", "header-subtitle", "global-alignment-badge",
      "btn-reload", "state-loading", "state-error", "error-message", "btn-retry",
      "state-empty", "btn-empty-reload", "workbench-content",
      "scene-picker-group", "select-scene", "btn-proj-unwarped", "btn-proj-warped", "projection-summary", "select-pair", "btn-resample", "btn-grid-overlay",
      "layer-label-left", "layer-label-right",
      "viewport-frame", "comparison-canvas", "swipe-handle",
      "mode-control-swipe", "mode-control-blend", "mode-control-flip",
      "range-swipe", "val-swipe", "range-blend", "val-blend",
      "btn-flip-layer", "val-flip-state",
      "preset-zero", "preset-brightness", "preset-edge",
      "tel-latlon", "tel-rc", "tel-radius", "tel-dn", "tel-shift", "tel-corr",
      "heatmap-canvas", "hm-min", "hm-max", "hm-readout",
      "tbody-surface-summary", "tbody-orientation", "kv-terrain",
      "ledger-summary", "ledger-list", "btn-approve", "approve-guard-reason",
      "api-status-line", "context-summary-text", "kv-reference",
      "capabilities-body", "sources-body",
      "select-audit-id", "btn-fetch-audit", "audit-json-view",
    ];
    for (const id of ids) {
      els[id] = document.getElementById(id);
    }
  }

  function decodeBase64Bytes(b64) {
    const bin = atob(b64);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i += 1) {
      out[i] = bin.charCodeAt(i);
    }
    return out;
  }

  function colorElevation(v) {
    const t = v / 255;
    const stops = [
      [0.0, [26, 40, 56]],
      [0.33, [64, 78, 76]],
      [0.65, [138, 108, 78]],
      [1.0, [218, 198, 174]],
    ];
    for (let i = 0; i < stops.length - 1; i += 1) {
      const [p0, c0] = stops[i];
      const [p1, c1] = stops[i + 1];
      if (t >= p0 && t <= p1) {
        const u = (t - p0) / (p1 - p0);
        return [
          Math.round(c0[0] + (c1[0] - c0[0]) * u),
          Math.round(c0[1] + (c1[1] - c0[1]) * u),
          Math.round(c0[2] + (c1[2] - c0[2]) * u),
        ];
      }
    }
    return [218, 198, 174];
  }

  function buildLayerCanvas(key, bytes, rows, cols, maskBytes = null) {
    const c = document.createElement("canvas");
    c.width = cols;
    c.height = rows;
    const ctx = c.getContext("2d");
    const img = ctx.createImageData(cols, rows);
    const d = img.data;

    for (let r = 0; r < rows; r += 1) {
      const cy = rows - 1 - r;
      for (let col = 0; col < cols; col += 1) {
        const idx = r * cols + col;
        const val = bytes[idx];
        const p = (cy * cols + col) * 4;
        if (key === "mola_elevation") {
          const [rr, gg, bb] = colorElevation(val);
          d[p] = rr;
          d[p + 1] = gg;
          d[p + 2] = bb;
        } else if (key === "ctx_edge" || key === "mola_edge") {
          d[p] = Math.min(255, Math.round(val * 1.05));
          d[p + 1] = Math.round(val * 0.96);
          d[p + 2] = Math.round(val * 0.88);
        } else {
          d[p] = val;
          d[p + 1] = val;
          d[p + 2] = val;
        }
        d[p + 3] = maskBytes ? (maskBytes[idx] > 0 ? 255 : 0) : 255;
      }
    }
    ctx.putImageData(img, 0, 0);
    return c;
  }

  function heatmapColor(val, domainAbs) {
    const clamped = Math.max(-domainAbs, Math.min(domainAbs, val));
    const norm = clamped / domainAbs;
    const base = [26, 24, 22];
    if (norm < 0) {
      const u = -norm;
      const target = [71, 120, 130];
      return `rgb(${Math.round(base[0] + (target[0] - base[0]) * u)}, ${Math.round(base[1] + (target[1] - base[1]) * u)}, ${Math.round(base[2] + (target[2] - base[2]) * u)})`;
    }
    if (norm < 0.65) {
      const u = norm / 0.65;
      const mid = [217, 104, 58];
      return `rgb(${Math.round(base[0] + (mid[0] - base[0]) * u)}, ${Math.round(base[1] + (mid[1] - base[1]) * u)}, ${Math.round(base[2] + (mid[2] - base[2]) * u)})`;
    }
    const u = (norm - 0.65) / 0.35;
    const mid = [217, 104, 58];
    const peak = [240, 179, 94];
    return `rgb(${Math.round(mid[0] + (peak[0] - mid[0]) * u)}, ${Math.round(mid[1] + (peak[1] - mid[1]) * u)}, ${Math.round(mid[2] + (peak[2] - mid[2]) * u)})`;
  }

  function setScreenState(view, message) {
    els["state-loading"].hidden = view !== "loading";
    els["state-error"].hidden = view !== "error";
    els["state-empty"].hidden = view !== "empty";
    els["workbench-content"].hidden = view !== "ready";
    if (view === "error" && message) {
      els["error-message"].textContent = message;
    }
  }

  function fmtSigned(v, digits = 4) {
    if (typeof v !== "number" || Number.isNaN(v)) return "--";
    return `${v >= 0 ? "+" : ""}${v.toFixed(digits)}`;
  }

  function getActiveMultiScene() {
    if (!state.multisceneData || !Array.isArray(state.multisceneData.scenes)) return null;
    return (
      state.multisceneData.scenes.find((s) => s.product_id === state.selectedSceneId) ||
      state.multisceneData.scenes[0] ||
      null
    );
  }

  function isBaselineSceneSelected() {
    return !state.selectedSceneId || !state.data || state.selectedSceneId === state.data.product_id;
  }

  function getActiveSurfaceObj() {
    return state.activeSurfaces[state.surface];
  }

  function getCorrAt(surfaceObj, dy, dx) {
    const idxY = surfaceObj.shifts.indexOf(dy);
    const idxX = surfaceObj.shifts.indexOf(dx);
    if (idxY < 0 || idxX < 0) return null;
    return surfaceObj.grid[idxY][idxX];
  }

  function clampShift(val) {
    const maxS = getActiveSurfaceObj().max_shift_px;
    return Math.max(-maxS, Math.min(maxS, val));
  }

  function setShift(dy, dx) {
    state.dy = clampShift(dy);
    state.dx = clampShift(dx);
    updateTelemetry();
    renderComparison();
    renderHeatmap();
  }

  function renderComparison() {
    if (!state.data) return;
    const def = PAIR_DEFS[state.pair];
    const isSide = state.mode === "side";
    const isSingle = def.overlayKey === null;

    const frame = els["viewport-frame"];
    const canvas = els["comparison-canvas"];
    const frameWidth = Math.max(260, frame.clientWidth || 640);
    const aspectSingle = state.cols / state.rows;

    const targetW = frameWidth;
    let targetH = isSide
      ? Math.round((frameWidth / 2) / aspectSingle)
      : Math.round(frameWidth / aspectSingle);
    if (!isSide && targetH > 620) {
      targetH = 620;
    }

    const dpr = window.devicePixelRatio || 1;
    canvas.style.width = `${targetW}px`;
    canvas.style.height = `${targetH}px`;
    canvas.width = Math.round(targetW * dpr);
    canvas.height = Math.round(targetH * dpr);

    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = "#0C0B0A";
    ctx.fillRect(0, 0, targetW, targetH);

    // Matches Python _shift_surface: src[r, c] vs dst[r - dy, c - dx] (scaled for preview downsampling)
    const shiftColPx = -state.dx / (state.previewStrideX || 1);
    const shiftRowPx = state.dy / (state.previewStrideY || 1);

    const drawRasterBox = (boxX, boxY, boxW, boxH, layerKey, applyShift, alpha = 1) => {
      const src = state.layerCanvases[layerKey];
      if (!src) return;
      const cellW = boxW / state.cols;
      const cellH = boxH / state.rows;
      ctx.save();
      ctx.beginPath();
      ctx.rect(boxX, boxY, boxW, boxH);
      ctx.clip();
      ctx.globalAlpha = alpha;
      ctx.imageSmoothingEnabled = !state.discrete;
      ctx.imageSmoothingQuality = "medium";
      const ox = applyShift ? shiftColPx * cellW : 0;
      const oy = applyShift ? shiftRowPx * cellH : 0;
      ctx.drawImage(src, boxX + ox, boxY + oy, boxW, boxH);
      ctx.restore();
    };

    const drawOverlayHelpers = (boxX, boxY, boxW, boxH, showShiftedFrame) => {
      const cellW = boxW / state.cols;
      const cellH = boxH / state.rows;

      if (state.showBounds) {
        ctx.save();
        ctx.strokeStyle = "rgba(230, 235, 240, 0.16)";
        ctx.lineWidth = 1;
        for (let g = 1; g < 4; g += 1) {
          const gx = Math.round(boxX + (boxW * g) / 4) + 0.5;
          const gy = Math.round(boxY + (boxH * g) / 4) + 0.5;
          ctx.beginPath();
          ctx.moveTo(gx, boxY);
          ctx.lineTo(gx, boxY + boxH);
          ctx.stroke();
          ctx.beginPath();
          ctx.moveTo(boxX, gy);
          ctx.lineTo(boxX + boxW, gy);
          ctx.stroke();
        }
        if (showShiftedFrame && (state.dx !== 0 || state.dy !== 0)) {
          ctx.strokeStyle = "#D9683A";
          ctx.setLineDash([5, 4]);
          ctx.lineWidth = 1.5;
          const ox = shiftColPx * cellW;
          const oy = shiftRowPx * cellH;
          ctx.strokeRect(boxX + ox + 0.5, boxY + oy + 0.5, boxW - 1, boxH - 1);
        }
        ctx.restore();
      }

      const barPx = (10 / (state.previewStrideX || 1)) * cellW;
      const km = (10 * state.data.grid_dimensions.mola_scale_km_per_px).toFixed(1);
      const bx = boxX + 12;
      const by = boxY + boxH - 14;
      ctx.save();
      ctx.fillStyle = "rgba(18, 17, 16, 0.84)";
      ctx.fillRect(bx - 4, by - 14, Math.max(barPx + 8, 86), 22);
      ctx.strokeStyle = "#F2ECE4";
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.moveTo(bx, by);
      ctx.lineTo(bx + barPx, by);
      ctx.stroke();
      ctx.fillStyle = "#F2ECE4";
      ctx.font = '12px "IBM Plex Mono", ui-monospace, "Cascadia Mono", Consolas, monospace';
      ctx.fillText(`~${km} km (10 px)`, bx, by - 4);
      ctx.restore();
    };

    if (isSide && !isSingle) {
      const gap = 4;
      const halfW = (targetW - gap) / 2;
      const imgW = Math.min(halfW, Math.round(targetH * aspectSingle));
      const imgH = Math.round(imgW / aspectSingle);
      const topY = Math.round((targetH - imgH) / 2);
      const leftX = Math.round((halfW - imgW) / 2);
      const rightX = Math.round(halfW + gap + (halfW - imgW) / 2);

      drawRasterBox(leftX, topY, imgW, imgH, def.baseKey, false, 1);
      drawRasterBox(rightX, topY, imgW, imgH, def.overlayKey, true, 1);
      drawOverlayHelpers(leftX, topY, imgW, imgH, false);
      drawOverlayHelpers(rightX, topY, imgW, imgH, true);

      ctx.fillStyle = "#2B2824";
      ctx.fillRect(halfW, 0, gap, targetH);

      state.drawBox = { x: leftX, y: topY, w: imgW, h: imgH, side: true, rightX };
      els["swipe-handle"].hidden = true;
    } else {
      const imgW = Math.min(targetW, Math.round(targetH * aspectSingle));
      const imgH = Math.round(imgW / aspectSingle);
      const offX = Math.round((targetW - imgW) / 2);
      const offY = Math.round((targetH - imgH) / 2);

      if (isSingle) {
        drawRasterBox(offX, offY, imgW, imgH, def.baseKey, def.baseKey === "ctx_brightness", 1);
        drawOverlayHelpers(offX, offY, imgW, imgH, def.baseKey === "ctx_brightness");
        els["swipe-handle"].hidden = true;
      } else if (state.mode === "swipe") {
        drawRasterBox(offX, offY, imgW, imgH, def.baseKey, false, 1);
        const splitX = offX + Math.round(imgW * state.swipePos);
        ctx.save();
        ctx.beginPath();
        ctx.rect(offX, offY, splitX - offX, imgH);
        ctx.clip();
        drawRasterBox(offX, offY, imgW, imgH, def.overlayKey, true, 1);
        ctx.restore();
        drawOverlayHelpers(offX, offY, imgW, imgH, true);

        els["swipe-handle"].hidden = false;
        els["swipe-handle"].style.left = `${(splitX / targetW) * 100}%`;
        els["swipe-handle"].style.top = `${offY}px`;
        els["swipe-handle"].style.height = `${imgH}px`;
        els["swipe-handle"].setAttribute("aria-valuenow", String(Math.round(state.swipePos * 100)));
      } else if (state.mode === "blend") {
        drawRasterBox(offX, offY, imgW, imgH, def.baseKey, false, 1);
        drawRasterBox(offX, offY, imgW, imgH, def.overlayKey, true, state.blendOpacity);
        drawOverlayHelpers(offX, offY, imgW, imgH, true);
        els["swipe-handle"].hidden = true;
      } else {
        const key = state.flipShowBase ? def.baseKey : def.overlayKey;
        drawRasterBox(offX, offY, imgW, imgH, key, !state.flipShowBase, 1);
        drawOverlayHelpers(offX, offY, imgW, imgH, !state.flipShowBase);
        els["swipe-handle"].hidden = true;
        els["val-flip-state"].textContent = state.flipShowBase
          ? `Showing ${def.baseLabel}`
          : `Showing ${def.overlayLabel}`;
      }
      state.drawBox = { x: offX, y: offY, w: imgW, h: imgH, side: false };
    }

    if (state.cursorCell && state.drawBox) {
      const { row, col } = state.cursorCell;
      const cellW = state.drawBox.w / state.cols;
      const cellH = state.drawBox.h / state.rows;
      const drawCross = (bx, by) => {
        const cx = bx + (col + 0.5) * cellW;
        const cy = by + (state.rows - 1 - row + 0.5) * cellH;
        ctx.save();
        ctx.strokeStyle = "rgba(243, 184, 86, 0.92)";
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(bx, Math.round(cy) + 0.5);
        ctx.lineTo(bx + state.drawBox.w, Math.round(cy) + 0.5);
        ctx.moveTo(Math.round(cx) + 0.5, by);
        ctx.lineTo(Math.round(cx) + 0.5, by + state.drawBox.h);
        ctx.stroke();
        ctx.restore();
      };
      drawCross(state.drawBox.x, state.drawBox.y);
      if (state.drawBox.side) {
        drawCross(state.drawBox.rightX, state.drawBox.y);
      }
    }

    els["layer-label-left"].innerHTML = isSingle
      ? `Single: <strong>${def.baseLabel}</strong>`
      : `Left / Overlay: <strong>${def.overlayLabel}</strong>`;
    els["layer-label-right"].innerHTML = isSingle
      ? `Overlay: <strong>None</strong>`
      : `Right / Base: <strong>${def.baseLabel}</strong>`;
  }

  function renderHeatmap(hoverCell = null) {
    if (!state.data) return;
    const surf = getActiveSurfaceObj();
    const n = surf.shifts.length;
    const canvas = els["heatmap-canvas"];
    const size = Math.max(160, Math.min(240, canvas.parentElement.clientWidth || 240));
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
        const av = Math.abs(v);
        if (av > maxAbs) maxAbs = av;
      }
    }
    const domain = Math.ceil(maxAbs * 20) / 20;
    els["hm-min"].textContent = `\u2212${domain.toFixed(2)}`;
    els["hm-max"].textContent = `+${domain.toFixed(2)}`;

    const cell = size / n;
    for (let ry = 0; ry < n; ry += 1) {
      for (let cx = 0; cx < n; cx += 1) {
        ctx.fillStyle = heatmapColor(surf.grid[ry][cx], domain);
        ctx.fillRect(cx * cell, ry * cell, Math.ceil(cell), Math.ceil(cell));
      }
    }

    const zeroIdx = surf.shifts.indexOf(0);
    if (zeroIdx >= 0) {
      ctx.strokeStyle = "rgba(230, 235, 240, 0.35)";
      ctx.lineWidth = 1;
      const zx = (zeroIdx + 0.5) * cell;
      const zy = (zeroIdx + 0.5) * cell;
      ctx.beginPath();
      ctx.moveTo(zx, 0);
      ctx.lineTo(zx, size);
      ctx.moveTo(0, zy);
      ctx.lineTo(size, zy);
      ctx.stroke();
    }

    const pY = surf.shifts.indexOf(surf.best_shift.dy);
    const pX = surf.shifts.indexOf(surf.best_shift.dx);
    if (pY >= 0 && pX >= 0) {
      ctx.strokeStyle = "#F2ECE4";
      ctx.lineWidth = 1.5;
      ctx.strokeRect(pX * cell + 1, pY * cell + 1, cell - 2, cell - 2);
    }

    const aY = surf.shifts.indexOf(state.dy);
    const aX = surf.shifts.indexOf(state.dx);
    if (aY >= 0 && aX >= 0) {
      ctx.strokeStyle = "#0C0B0A";
      ctx.lineWidth = 3;
      ctx.strokeRect(aX * cell + 0.5, aY * cell + 0.5, cell - 1, cell - 1);
      ctx.strokeStyle = "#D9683A";
      ctx.lineWidth = 1.5;
      ctx.strokeRect(aX * cell + 0.5, aY * cell + 0.5, cell - 1, cell - 1);
    }

    const active = hoverCell || { dy: state.dy, dx: state.dx };
    const val = getCorrAt(surf, active.dy, active.dx);
    els["hm-readout"].textContent = `(${active.dy >= 0 ? "+" : ""}${active.dy}, ${active.dx >= 0 ? "+" : ""}${active.dx}) \u2192 ${fmtSigned(val, 4)}`;
  }

  function updateTelemetry() {
    if (!state.data) return;
    const scale = state.data.grid_dimensions.mola_scale_km_per_px;
    const ctxNorthPx = -state.dy;
    const ctxEastPx = -state.dx;
    const dirN = ctxNorthPx === 0 ? "0 px" : `${Math.abs(ctxNorthPx)} px ${ctxNorthPx > 0 ? "N" : "S"}`;
    const dirE = ctxEastPx === 0 ? "0 px" : `${Math.abs(ctxEastPx)} px ${ctxEastPx > 0 ? "E" : "W"}`;
    const radialKm = Math.hypot(state.dy, state.dx) * scale;
    els["tel-shift"].textContent = `dy=${state.dy >= 0 ? "+" : ""}${state.dy}, dx=${state.dx >= 0 ? "+" : ""}${state.dx} (${dirN}, ${dirE}; ~${radialKm.toFixed(1)} km)`;

    const surf = getActiveSurfaceObj();
    const corr = getCorrAt(surf, state.dy, state.dx);
    els["tel-corr"].textContent = `${fmtSigned(corr, 4)} (zero ${fmtSigned(surf.zero_shift_corr, 4)})`;

    if (!state.cursorCell) {
      els["tel-latlon"].textContent = "Hover canvas";
      els["tel-rc"].textContent = "--";
      els["tel-radius"].textContent = "--";
      els["tel-dn"].textContent = "--";
      return;
    }

    const { row, col } = state.cursorCell;
    const ms = state.projection === "warped" ? getActiveMultiScene() : null;
    const b = ms && ms.bounds_east_north ? ms.bounds_east_north : state.data.bounds_east_north;
    const lat = b.south_lat_deg + (row / Math.max(1, state.rows - 1)) * (b.north_lat_deg - b.south_lat_deg);
    const lon = b.west_lon_deg + (col / Math.max(1, state.cols - 1)) * (b.east_lon_deg - b.west_lon_deg);
    els["tel-latlon"].textContent = `${lat.toFixed(4)}\u00b0N, ${lon.toFixed(4)}\u00b0E`;
    els["tel-rc"].textContent = `r=${row}, c=${col}`;

    const minR = ms && ms.mola_patch_stats ? ms.mola_patch_stats.radius_min_km : state.data.terrain_stats.min_radius_km;
    const maxR = ms && ms.mola_patch_stats ? ms.mola_patch_stats.radius_max_km : state.data.terrain_stats.max_radius_km;
    const elevDn = state.layersRaw.mola_elevation[row * state.cols + col];
    const radiusKm = minR + (elevDn / 255) * (maxR - minR);
    els["tel-radius"].textContent = `~${radiusKm.toFixed(3)} km`;

    const def = PAIR_DEFS[state.pair];
    const baseDn = state.layersRaw[def.baseKey][row * state.cols + col];
    if (def.overlayKey) {
      const sRow = row + state.dy;
      const sCol = col + state.dx;
      const inBounds = sRow >= 0 && sRow < state.rows && sCol >= 0 && sCol < state.cols;
      const ovMask = state.layersMask[def.overlayKey];
      const inSwath = inBounds && (!ovMask || ovMask[sRow * state.cols + sCol] > 0);
      const ovDn = inSwath ? state.layersRaw[def.overlayKey][sRow * state.cols + sCol] : "out";
      els["tel-dn"].textContent = `${baseDn} / ${ovDn}`;
    } else {
      els["tel-dn"].textContent = `${baseDn} / --`;
    }
  }

  function renderTablesAndLedger() {
    const d = state.data;
    const ms = state.projection === "warped" ? getActiveMultiScene() : null;
    const isWarped = state.projection === "warped" && (ms || state.warpedData);

    const activeProductId = ms ? ms.product_id : d.product_id;
    els["header-product-id"].textContent = activeProductId;
    if (ms) {
      const ps = ms.mola_patch_stats;
      const dm = ms.detector_mode;
      els["header-subtitle"].textContent =
        `${ms.rationale_desc} \u00b7 ${ms.mola_tile} (${ps.grid_rows}\u00d7${ps.grid_cols} MOLA \u00b7 sum=${dm.spatial_summing}, sfp=${dm.sample_first_pixel})`;
    } else {
      els["header-subtitle"].textContent =
        `MRO CTX vs. MOLA MEG128 (${d.grid_dimensions.rows}\u00d7${d.grid_dimensions.cols} patch \u00b7 ${d.grid_dimensions.mola_scale_km_per_px} km/px \u00b7 ~${d.grid_dimensions.resolution_ratio_approx}\u00d7 ratio)`;
    }

    const verified = d.ctx_mola_alignment_verified === true && (!ms || ms.ctx_mola_alignment_verified === true);
    els["global-alignment-badge"].className = `status-marker ${verified ? "is-verified" : "is-unverified"}`;
    els["global-alignment-badge"].innerHTML = `<span class="status-glyph" aria-hidden="true">${verified ? "\u25a0" : "\u25a1"}</span> ${verified ? "VERIFIED" : "UNVERIFIED"}`;

    const rows = isWarped
      ? [
          ["Cal vs. Lambert", state.activeSurfaces.brightness_vs_hillshade],
          ["Grad vs. Lambert", state.activeSurfaces.edge_vs_slope],
        ]
      : [
          ["Photo vs. hillshade", state.activeSurfaces.brightness_vs_hillshade],
          ["Edges vs. slopes", state.activeSurfaces.edge_vs_slope],
        ];
    els["tbody-surface-summary"].innerHTML = rows.map(([name, s]) => {
      const offsetText = s.subpixel_peak
        ? `${Math.round(s.subpixel_peak.radial_m)} m sub`
        : `~${s.best_shift_approx_km.radial_km.toFixed(2)} km`;
      return `
      <tr>
        <td>${name}</td>
        <td class="num">${fmtSigned(s.zero_shift_corr, 4)}</td>
        <td class="num">${fmtSigned(s.best_shift.corr, 4)}</td>
        <td class="num">(${s.best_shift.dy >= 0 ? "+" : ""}${s.best_shift.dy}, ${s.best_shift.dx >= 0 ? "+" : ""}${s.best_shift.dx})</td>
        <td class="num">${offsetText}</td>
      </tr>
    `;
    }).join("");

    const oriList = state.activeOrientationChecks;
    const bestOri = oriList.reduce((a, b) => (b.best_corr > a.best_corr ? b : a));
    els["tbody-orientation"].innerHTML = oriList.map((o) => `
      <tr class="${o.orientation === bestOri.orientation ? "row-best" : ""}">
        <td class="mono">${o.orientation}</td>
        <td class="num">${fmtSigned(o.zero_shift_corr, 4)}</td>
        <td class="num">${fmtSigned(o.best_corr, 4)}</td>
        <td class="num">(${o.best_dy >= 0 ? "+" : ""}${o.best_dy}, ${o.best_dx >= 0 ? "+" : ""}${o.best_dx})</td>
      </tr>
    `).join("");

    if (ms) {
      const ps = ms.mola_patch_stats;
      const dm = ms.detector_mode;
      const ang = ms.archived_angles_deg;
      els["kv-terrain"].innerHTML = `
        <div><dt>Elevation relief</dt><dd class="mono">${ps.relief_km.toFixed(3)} km${ps.low_topographic_relief_albedo_dominated ? " (flat/albedo)" : ""}</dd></div>
        <div><dt>Radius range</dt><dd class="mono">${ps.radius_min_km.toFixed(3)}-${ps.radius_max_km.toFixed(3)} km</dd></div>
        <div><dt>Emission / Incidence</dt><dd class="mono">${ang.emission}\u00b0 / ${ang.incidence}\u00b0</dd></div>
        <div><dt>CTX mode &amp; size</dt><dd class="mono">${dm.lines.toLocaleString()} \u00d7 ${dm.samples.toLocaleString()} (sum=${dm.spatial_summing}, sfp=${dm.sample_first_pixel})</dd></div>
      `;
    } else {
      const ts = d.terrain_stats;
      const ill = d.illumination_reference;
      const dims = d.grid_dimensions;
      els["kv-terrain"].innerHTML = `
        <div><dt>Elevation relief</dt><dd class="mono">${ts.relief_km.toFixed(3)} km</dd></div>
        <div><dt>Radius range</dt><dd class="mono">${ts.min_radius_km.toFixed(3)}-${ts.max_radius_km.toFixed(3)} km</dd></div>
        <div><dt>Sun azimuth / elev</dt><dd class="mono">${ill.sun_azimuth_deg}\u00b0 / ${ill.sun_elevation_deg}\u00b0</dd></div>
        <div><dt>CTX source size</dt><dd class="mono">${dims.ctx_source_lines.toLocaleString()} \u00d7 ${dims.ctx_active_samples.toLocaleString()}</dd></div>
      `;
    }

    const ledger = d.verification_ledger || [];
    const passed = ledger.filter((item) => item.verified === true).length;
    els["ledger-summary"].textContent = `${passed} of ${ledger.length} checks verified \u00b7 ${ledger.length - passed} still open`;
    els["ledger-list"].innerHTML = ledger.map((item) => `
      <li class="verdict-row">
        <span class="status-marker ${item.verified ? "is-verified" : "is-unverified"}"><span class="status-glyph" aria-hidden="true">${item.verified ? "\u25a0" : "\u25a1"}</span> ${item.verified ? "VERIFIED" : "UNVERIFIED"}</span>
        <div>
          <div class="verdict-label">${escapeHtml(item.label)}</div>
          <code class="verdict-id">${escapeHtml(item.id)}</code>
          <p class="verdict-note">${escapeHtml(item.note)}</p>
        </div>
      </li>
    `).join("");

    els["btn-approve"].disabled = !(d.ctx_mola_alignment_verified === true && d.scientific_processing_approved === true);

    const ref = d.reference_context;
    if (ms) {
      const mCal = ms.comparisons.spice_dem_cal_vs_lambert;
      const mGrad = ms.comparisons.spice_dem_cal_grad_vs_lam_grad;
      const mHp = ms.comparisons.spice_dem_cal_hp_vs_lam_hp;
      const closureNm = (ms.projection_model.sincpt_closure_validation.max_error_m * 1e9).toFixed(2);
      const isFlat = ms.mola_patch_stats.low_topographic_relief_albedo_dominated;
      els["projection-summary"].innerHTML = isFlat
        ? `Zero-spline SPICE/DEM (${ms.mola_tile}) &middot; flat plain (${ms.mola_patch_stats.relief_km} km relief) &middot; HP/Grad peak <strong>(0, 0)</strong> (<strong>${Math.round(mGrad.subpixel_peak.radial_m)} m</strong> grad sub-px)`
        : `Zero-spline SPICE/DEM (${ms.mola_tile}) &middot; peak <strong>(0, 0)</strong> &middot; sub-pixel <strong>${Math.round(mCal.subpixel_peak.radial_m)} m</strong> Lambertian / <strong>${Math.round(mGrad.subpixel_peak.radial_m)} m</strong> grad`;
      els["context-summary-text"].textContent = isFlat
        ? `${ms.product_id} (${ms.rationale_desc}) spans a nearly flat volcanic plain (${ms.mola_patch_stats.relief_km} km relief, median slope ${ms.mola_patch_stats.slope_deg_median}\u00b0) where broad-scale brightness is albedo-dominated; local-contrast high-pass (${fmtSigned(mHp.zero_shift_corr, 4)}) and gradient (${fmtSigned(mGrad.zero_shift_corr, 4)}, ${mGrad.subpixel_peak.radial_m} m sub-px) lock to (0, 0) with ${closureNm} nm SPICE sincpt closure. Native pixel registration and USGS ISIS parity remain unverified.`
        : `${ms.product_id} (${ms.rationale_desc}) projected via zero-spline per-block-line spkpos+pxform (${closureNm} nm max sincpt closure) and mode-aware ctxcal.txt (${ms.detector_mode.dark_reference_mode}) locks to (0, 0) across Lambertian (${fmtSigned(mCal.zero_shift_corr, 4)}, ${mCal.subpixel_peak.radial_m} m sub-px), high-pass (${fmtSigned(mHp.zero_shift_corr, 4)}), and gradient (${fmtSigned(mGrad.zero_shift_corr, 4)}, ${mGrad.subpixel_peak.radial_m} m sub-px). Native CTX pixel registration and USGS ISIS parity remain unverified.`;
      const b = ms.bounds_east_north;
      const ps = ms.mola_patch_stats;
      els["kv-reference"].innerHTML = `
        <div><dt>MOLA MEG128 tile</dt><dd class="mono">${ms.mola_tile}</dd></div>
        <div><dt>SPICE sincpt closure</dt><dd class="mono">${closureNm} nm max</dd></div>
        <div><dt>Terrain parallax</dt><dd class="mono">${ms.projection_model.terrain_parallax_m.min}-${ms.projection_model.terrain_parallax_m.max} m</dd></div>
        <div><dt>Bounds (East/North)</dt><dd class="mono">${b.south_lat_deg}-${b.north_lat_deg}\u00b0N, ${b.west_lon_deg}-${b.east_lon_deg}\u00b0E</dd></div>
        <div><dt>Dark reference mode</dt><dd class="mono">${ms.detector_mode.dark_reference_mode}</dd></div>
        <div><dt>Approval state</dt><dd class="mono">scientific_processing_approved = ${String(ms.scientific_processing_approved)}</dd></div>
      `;
    } else if (isWarped) {
      const w = state.warpedData;
      const wCal = w.comparisons.spice_dem_cal_vs_lambert;
      const wGrad = w.comparisons.spice_dem_cal_grad_vs_lambert_grad;
      els["projection-summary"].innerHTML =
        `8-kernel SPICE/DEM + ctxcal.txt &middot; peak <strong>(0, 0)</strong> &middot; sub-pixel <strong>${Math.round(wCal.subpixel_peak.radial_m)} m</strong> Lambertian / <strong>${Math.round(wGrad.subpixel_peak.radial_m)} m</strong> grad`;
      els["context-summary-text"].textContent =
        `8-kernel SPICE/DEM ray projection (spline max err ${w.projection_model.spline_held_out_validation.max_error_m} m) + ctxcal.txt flat-fielding collapses the ~3.5-4.3 km unwarped drift to (0, 0) integer shift (${wCal.subpixel_peak.radial_m} m Lambertian; ${wGrad.subpixel_peak.radial_m} m gradient). Native 5.6 m CTX registration and USGS ISIS parity remain unverified.`;
      const ts = d.terrain_stats;
      els["kv-reference"].innerHTML = `
        <div><dt>MROX_0005 rows audited</dt><dd class="mono">${ref.mrox0005_rows_audited}</dd></div>
        <div><dt>ODE outline IoU (NONE)</dt><dd class="mono">${ref.ode_outline_iou_none.toFixed(4)}</dd></div>
        <div><dt>DEM outline IoU (NONE)</dt><dd class="mono">${ref.dem_outline_iou_none.toFixed(4)}</dd></div>
        <div><dt>Bounds (East/North)</dt><dd class="mono">${d.bounds_east_north.south_lat_deg}-${d.bounds_east_north.north_lat_deg}\u00b0N, ${d.bounds_east_north.west_lon_deg}-${d.bounds_east_north.east_lon_deg}\u00b0E</dd></div>
        <div><dt>Median radius</dt><dd class="mono">${ts.median_radius_km.toFixed(3)} km</dd></div>
        <div><dt>Approval state</dt><dd class="mono">scientific_processing_approved = ${String(d.scientific_processing_approved)}</dd></div>
      `;
    } else {
      const b0 = d.correlations.brightness_vs_hillshade.best_shift;
      const km0 = d.correlations.brightness_vs_hillshade.best_shift_approx_km.radial_km;
      const hasWarped = Boolean(state.warpedData || state.multisceneData);
      els["projection-summary"].innerHTML =
        `Unwarped bounding box &middot; peak <strong>(${b0.dy}, ${b0.dx})</strong> ~${km0.toFixed(2)} km${hasWarped ? " &middot; switch to SPICE/DEM to see (0, 0) collapse" : ""}`;
      els["context-summary-text"].textContent = ref.alignment_status_summary;
      const ts = d.terrain_stats;
      els["kv-reference"].innerHTML = `
        <div><dt>MROX_0005 rows audited</dt><dd class="mono">${ref.mrox0005_rows_audited}</dd></div>
        <div><dt>ODE outline IoU (NONE)</dt><dd class="mono">${ref.ode_outline_iou_none.toFixed(4)}</dd></div>
        <div><dt>DEM outline IoU (NONE)</dt><dd class="mono">${ref.dem_outline_iou_none.toFixed(4)}</dd></div>
        <div><dt>Bounds (East/North)</dt><dd class="mono">${d.bounds_east_north.south_lat_deg}-${d.bounds_east_north.north_lat_deg}\u00b0N, ${d.bounds_east_north.west_lon_deg}-${d.bounds_east_north.east_lon_deg}\u00b0E</dd></div>
        <div><dt>Median radius</dt><dd class="mono">${ts.median_radius_km.toFixed(3)} km</dd></div>
        <div><dt>Approval state</dt><dd class="mono">scientific_processing_approved = ${String(d.scientific_processing_approved)}</dd></div>
      `;
    }
  }

  function escapeHtml(str) {
    return String(str ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function syncProjectionButtons() {
    if (els["btn-proj-unwarped"]) {
      const allowUnwarped = isBaselineSceneSelected();
      els["btn-proj-unwarped"].disabled = !allowUnwarped;
      els["btn-proj-unwarped"].title = allowUnwarped
        ? "Compare unwarped bounding-box baseline on T01_000883"
        : "Unwarped bounding-box baseline is only archived for T01_000883_2006_XI_20N281W";
    }
    document.querySelectorAll("[data-projection]").forEach((b) => {
      const active = b.dataset.projection === state.projection;
      b.classList.toggle("active", active);
      b.setAttribute("aria-pressed", String(active));
    });
  }

  function applyProjection(mode) {
    if (!state.data) return;
    const hasWarped = Boolean(state.warpedData || getActiveMultiScene());
    if (!isBaselineSceneSelected() && hasWarped) {
      state.projection = "warped";
    } else {
      state.projection = mode === "warped" && hasWarped ? "warped" : "unwarped";
    }
    syncProjectionButtons();

    state.layersRaw = {};
    state.layersMask = {};
    state.layerCanvases = {};
    state.cursorCell = null;

    if (state.projection === "warped") {
      const ms = getActiveMultiScene();
      if (ms && ms.workbench_preview && ms.workbench_preview.layers_u8_b64) {
        const wp = ms.workbench_preview;
        const wl = wp.layers_u8_b64;
        state.rows = wp.rows;
        state.cols = wp.cols;
        state.previewStrideY = wp.stride_y || 1;
        state.previewStrideX = wp.stride_x || 1;

        const calMask = decodeBase64Bytes(wl.ctx_warped_mask);
        const gradMask = decodeBase64Bytes(wl.ctx_warped_grad_mask);
        const mapped = {
          ctx_brightness: [decodeBase64Bytes(wl.ctx_warped_cal), calMask],
          mola_hillshade: [decodeBase64Bytes(wl.mola_lambert), null],
          mola_elevation: [decodeBase64Bytes(wl.mola_elevation), null],
          ctx_edge: [decodeBase64Bytes(wl.ctx_warped_grad), gradMask],
          mola_edge: [decodeBase64Bytes(wl.mola_lambert_grad), null],
        };
        for (const [key, [bytes, mask]] of Object.entries(mapped)) {
          state.layersRaw[key] = bytes;
          state.layersMask[key] = mask;
          state.layerCanvases[key] = buildLayerCanvas(key, bytes, state.rows, state.cols, mask);
        }

        PAIR_DEFS.brightness_hillshade.baseLabel = "MOLA IAU_MARS Lambertian";
        PAIR_DEFS.brightness_hillshade.overlayLabel = "SPICE/DEM calibrated CTX";
        PAIR_DEFS.edge_slope.baseLabel = "MOLA Lambertian gradient";
        PAIR_DEFS.edge_slope.overlayLabel = "SPICE/DEM CTX gradient";
        PAIR_DEFS.brightness_elevation.overlayLabel = "SPICE/DEM calibrated CTX";
        PAIR_DEFS.single_ctx.baseLabel = "SPICE/DEM calibrated CTX (shifted)";
        PAIR_DEFS.single_hillshade.baseLabel = "MOLA IAU_MARS Lambertian";

        state.activeSurfaces = {
          brightness_vs_hillshade: ms.comparisons.spice_dem_cal_vs_lambert,
          edge_vs_slope: ms.comparisons.spice_dem_cal_grad_vs_lam_grad,
        };
        state.activeOrientationChecks =
          ms.mola_patch_stats.low_topographic_relief_albedo_dominated && ms.orientation_checks_grad
            ? ms.orientation_checks_grad
            : ms.orientation_checks;
        if (ms.mola_patch_stats.low_topographic_relief_albedo_dominated && state.surface !== "edge_vs_slope") {
          state.surface = "edge_vs_slope";
          syncSurfaceButtons();
        }
        els["api-status-line"].textContent =
          `Loaded /api/v1/audits/ctx_multiscene_alignment \u00b7 ${ms.product_id} (${wp.orig_rows}\u00d7${wp.orig_cols} MOLA)`;
      } else {
        const w = state.warpedData;
        const wl = w.layers_u8_b64;
        state.rows = state.data.grid_dimensions.rows;
        state.cols = state.data.grid_dimensions.cols;
        state.previewStrideY = 1;
        state.previewStrideX = 1;

        const calMask = decodeBase64Bytes(wl.ctx_warped_mask);
        const gradMask = decodeBase64Bytes(wl.ctx_warped_grad_mask);
        const mapped = {
          ctx_brightness: [decodeBase64Bytes(wl.ctx_warped_cal), calMask],
          mola_hillshade: [decodeBase64Bytes(wl.mola_lambert), null],
          mola_elevation: [decodeBase64Bytes(wl.mola_elevation), null],
          ctx_edge: [decodeBase64Bytes(wl.ctx_warped_grad), gradMask],
          mola_edge: [decodeBase64Bytes(wl.mola_lambert_grad), null],
        };
        for (const [key, [bytes, mask]] of Object.entries(mapped)) {
          state.layersRaw[key] = bytes;
          state.layersMask[key] = mask;
          state.layerCanvases[key] = buildLayerCanvas(key, bytes, state.rows, state.cols, mask);
        }

        PAIR_DEFS.brightness_hillshade.baseLabel = "MOLA IAU_MARS Lambertian";
        PAIR_DEFS.brightness_hillshade.overlayLabel = "SPICE/DEM calibrated CTX";
        PAIR_DEFS.edge_slope.baseLabel = "MOLA Lambertian gradient";
        PAIR_DEFS.edge_slope.overlayLabel = "SPICE/DEM CTX gradient";
        PAIR_DEFS.brightness_elevation.overlayLabel = "SPICE/DEM calibrated CTX";
        PAIR_DEFS.single_ctx.baseLabel = "SPICE/DEM calibrated CTX (shifted)";
        PAIR_DEFS.single_hillshade.baseLabel = "MOLA IAU_MARS Lambertian";

        state.activeSurfaces = {
          brightness_vs_hillshade: w.comparisons.spice_dem_cal_vs_lambert,
          edge_vs_slope: w.comparisons.spice_dem_cal_grad_vs_lambert_grad,
        };
        state.activeOrientationChecks = w.orientation_checks;
        els["api-status-line"].textContent = `Loaded /api/v1/audits/ctx_warped_alignment \u00b7 SPICE/DEM ${state.rows}\u00d7${state.cols}`;
      }
    } else {
      const d = state.data;
      state.rows = d.grid_dimensions.rows;
      state.cols = d.grid_dimensions.cols;
      state.previewStrideY = 1;
      state.previewStrideX = 1;
      for (const [key, b64] of Object.entries(d.layers_u8_b64)) {
        const bytes = decodeBase64Bytes(b64);
        state.layersRaw[key] = bytes;
        state.layersMask[key] = null;
        state.layerCanvases[key] = buildLayerCanvas(key, bytes, state.rows, state.cols, null);
      }

      PAIR_DEFS.brightness_hillshade.baseLabel = "MOLA hillshade (simulated sun)";
      PAIR_DEFS.brightness_hillshade.overlayLabel = "CTX brightness preview";
      PAIR_DEFS.edge_slope.baseLabel = "MOLA slope gradient";
      PAIR_DEFS.edge_slope.overlayLabel = "CTX edge gradient";
      PAIR_DEFS.brightness_elevation.overlayLabel = "CTX brightness preview";
      PAIR_DEFS.single_ctx.baseLabel = "CTX brightness preview (shifted)";
      PAIR_DEFS.single_hillshade.baseLabel = "MOLA hillshade";

      state.activeSurfaces = {
        brightness_vs_hillshade: d.correlations.brightness_vs_hillshade,
        edge_vs_slope: d.correlations.edge_vs_slope,
      };
      state.activeOrientationChecks = d.correlations.orientation_checks;
      els["api-status-line"].textContent = `Loaded /api/v1/audits/ctx_mola_alignment \u00b7 unwarped ${state.rows}\u00d7${state.cols}`;
    }

    state.dx = 0;
    state.dy = 0;
    renderTablesAndLedger();
    updateTelemetry();
    renderComparison();
    renderHeatmap();
  }

  async function loadDiagnostic() {
    setScreenState("loading");
    try {
      const resp = await fetch("/api/v1/audits/ctx_mola_alignment", { cache: "no-store" });
      if (resp.status === 404) {
        setScreenState("empty");
        return;
      }
      if (!resp.ok) {
        throw new Error(`HTTP ${resp.status} while reading /api/v1/audits/ctx_mola_alignment`);
      }
      const env = await resp.json();
      const d = env && env.data ? env.data : null;
      if (!d || !d.layers_u8_b64 || !d.grid_dimensions || !d.correlations) {
        setScreenState("empty");
        return;
      }

      state.data = d;
      state.rows = d.grid_dimensions.rows;
      state.cols = d.grid_dimensions.cols;

      state.warpedData = null;
      try {
        const wResp = await fetch("/api/v1/audits/ctx_warped_alignment", { cache: "no-store" });
        if (wResp.ok) {
          const wEnv = await wResp.json();
          const wd = wEnv && wEnv.data ? wEnv.data : null;
          if (
            wd &&
            wd.layers_u8_b64 &&
            wd.comparisons &&
            wd.comparisons.spice_dem_cal_vs_lambert &&
            wd.comparisons.spice_dem_cal_vs_lambert.grid
          ) {
            state.warpedData = wd;
          }
        }
      } catch (_ignored) {
        state.warpedData = null;
      }

      state.multisceneData = null;
      try {
        const mResp = await fetch("/api/v1/audits/ctx_multiscene_alignment", { cache: "no-store" });
        if (mResp.ok) {
          const mEnv = await mResp.json();
          const md = mEnv && mEnv.data ? mEnv.data : null;
          if (
            md &&
            Array.isArray(md.scenes) &&
            md.scenes.length > 0 &&
            md.scenes[0].workbench_preview &&
            md.scenes[0].comparisons &&
            md.scenes[0].comparisons.spice_dem_cal_vs_lambert &&
            md.scenes[0].comparisons.spice_dem_cal_vs_lambert.grid
          ) {
            state.multisceneData = md;
          }
        }
      } catch (_ignored) {
        state.multisceneData = null;
      }

      if (els["select-scene"] && els["scene-picker-group"]) {
        if (state.multisceneData) {
          els["select-scene"].innerHTML = state.multisceneData.scenes
            .map((sc) => {
              const dm = sc.detector_mode;
              const label = `${sc.product_id.slice(0, 10)} \u2014 ${sc.rationale_desc} (sum=${dm.spatial_summing}, ${sc.mola_patch_stats.relief_km} km)`;
              return `<option value="${escapeHtml(sc.product_id)}">${escapeHtml(label)}</option>`;
            })
            .join("");
          if (
            !state.selectedSceneId ||
            !state.multisceneData.scenes.some((s) => s.product_id === state.selectedSceneId)
          ) {
            state.selectedSceneId = state.multisceneData.scenes[0].product_id;
          }
          els["select-scene"].value = state.selectedSceneId;
          els["scene-picker-group"].hidden = false;
        } else {
          state.selectedSceneId = d.product_id;
          els["scene-picker-group"].hidden = true;
        }
      }

      const hasWarped = Boolean(state.warpedData || state.multisceneData);
      if (els["btn-proj-warped"]) {
        els["btn-proj-warped"].disabled = !hasWarped;
        els["btn-proj-warped"].title = hasWarped
          ? "View zero-spline 8-kernel SPICE/DEM-projected and ctxcal.txt-calibrated CTX over IAU_MARS Lambertian shading"
          : "Generate ctx_multiscene_alignment_audit.json or ctx_warped_alignment_audit.json to enable SPICE/DEM view";
      }

      if (state.projection === "warped" && !hasWarped) {
        state.projection = "unwarped";
      }

      setScreenState("ready");
      applyProjection(state.projection);
    } catch (err) {
      setScreenState("error", err && err.message ? err.message : "Failed to load diagnostic payload.");
    }
  }
  async function loadCapabilitiesTab() {
    els["capabilities-body"].textContent = "Loading /api/v1/capabilities...";
    try {
      const r = await fetch("/api/v1/capabilities", { cache: "no-store" });
      if (!r.ok) throw new Error(`HTTP ${r.status}`);
      const d = await r.json();
      els["capabilities-body"].innerHTML = `
        <dl class="kv-grid kv-wide">
          <div><dt>Research target</dt><dd>${escapeHtml(d.research_target)}</dd></div>
          <div><dt>Implemented</dt><dd class="mono">${d.implemented.map(escapeHtml).join(", ")}</dd></div>
          <div><dt>Not available</dt><dd class="mono">${d.not_available.map(escapeHtml).join(", ")}</dd></div>
          <div><dt>Scientific approval</dt><dd class="mono">${String(d.scientific_processing_approved)}</dd></div>
        </dl>`;
    } catch (e) {
      els["capabilities-body"].textContent = `Could not query /api/v1/capabilities (${e.message}).`;
    }
  }

  async function loadSourcesTab() {
    els["sources-body"].textContent = "Loading /api/v1/sources...";
    try {
      const r = await fetch("/api/v1/sources", { cache: "no-store" });
      if (!r.ok) throw new Error(`HTTP ${r.status}`);
      const d = await r.json();
      const rows = (d.records || []).map((rec) => `
        <tr>
          <td class="mono">${escapeHtml(rec.record_id)}</td>
          <td>${escapeHtml(rec.mission)}</td>
          <td>${escapeHtml(rec.instrument)}</td>
          <td>${escapeHtml(rec.status)}</td>
          <td class="mono">${escapeHtml(rec.product_identifier || "--")}</td>
        </tr>`).join("");
      els["sources-body"].innerHTML = rows
        ? `<div class="table-wrap"><table class="data-table"><thead><tr><th>Record</th><th>Mission</th><th>Instrument</th><th>Status</th><th>Product ID</th></tr></thead><tbody>${rows}</tbody></table></div>`
        : "No source catalog records returned.";
    } catch (e) {
      els["sources-body"].textContent = `Could not query /api/v1/sources (${e.message}).`;
    }
  }

  async function fetchAuditJson() {
    const id = els["select-audit-id"].value;
    els["audit-json-view"].textContent = `Fetching /api/v1/audits/${id}...`;
    try {
      const r = await fetch(`/api/v1/audits/${encodeURIComponent(id)}`, { cache: "no-store" });
      const text = await r.text();
      if (!r.ok) {
        els["audit-json-view"].textContent = `HTTP ${r.status}: ${text}`;
        return;
      }
      const parsed = JSON.parse(text);
      if (parsed.data && parsed.data.layers_u8_b64) {
        parsed.data.layers_u8_b64 = Object.fromEntries(
          Object.entries(parsed.data.layers_u8_b64).map(([k, v]) => [k, `<base64 uint8, ${v.length} chars>`])
        );
      }
      els["audit-json-view"].textContent = JSON.stringify(parsed, null, 2);
    } catch (e) {
      els["audit-json-view"].textContent = `Error reading audit: ${e.message}`;
    }
  }

  function updateModeControls() {
    const isSingle = PAIR_DEFS[state.pair].overlayKey === null;
    els["mode-control-swipe"].hidden = state.mode !== "swipe" || isSingle;
    els["mode-control-blend"].hidden = state.mode !== "blend" || isSingle;
    els["mode-control-flip"].hidden = state.mode !== "flip" || isSingle;
    document.querySelectorAll("[data-mode]").forEach((b) => {
      const active = b.dataset.mode === state.mode;
      b.classList.toggle("active", active);
      b.setAttribute("aria-pressed", String(active));
    });
  }

  function syncSurfaceButtons() {
    document.querySelectorAll("[data-surface]").forEach((b) => {
      const active = b.dataset.surface === state.surface;
      b.classList.toggle("active", active);
      b.setAttribute("aria-pressed", String(active));
    });
  }

  function pointerToCell(clientX, clientY) {
    if (!state.drawBox) return null;
    const rect = els["comparison-canvas"].getBoundingClientRect();
    let x = clientX - rect.left;
    const y = clientY - rect.top;
    if (state.drawBox.side && x > state.drawBox.rightX) {
      x -= state.drawBox.rightX - state.drawBox.x;
    }
    const col = Math.floor(((x - state.drawBox.x) / state.drawBox.w) * state.cols);
    const cy = Math.floor(((y - state.drawBox.y) / state.drawBox.h) * state.rows);
    const row = state.rows - 1 - cy;
    if (col < 0 || col >= state.cols || row < 0 || row >= state.rows) return null;
    return { row, col };
  }

  function pointerToHeatmapShift(clientX, clientY) {
    if (!state.data) return null;
    const surf = getActiveSurfaceObj();
    const rect = els["heatmap-canvas"].getBoundingClientRect();
    const n = surf.shifts.length;
    const ci = Math.max(0, Math.min(n - 1, Math.floor(((clientX - rect.left) / rect.width) * n)));
    const ri = Math.max(0, Math.min(n - 1, Math.floor(((clientY - rect.top) / rect.height) * n)));
    return { dy: surf.shifts[ri], dx: surf.shifts[ci] };
  }

  function bindEvents() {
    els["btn-reload"].addEventListener("click", loadDiagnostic);
    els["btn-retry"].addEventListener("click", loadDiagnostic);
    els["btn-empty-reload"].addEventListener("click", loadDiagnostic);

    document.querySelectorAll("[data-projection]").forEach((btn) => {
      btn.addEventListener("click", () => {
        if (!btn.disabled) {
          applyProjection(btn.dataset.projection);
        }
      });
    });
    if (els["select-scene"]) {
      els["select-scene"].addEventListener("change", (e) => {
        state.selectedSceneId = e.target.value;
        const nextMode = isBaselineSceneSelected() ? state.projection : "warped";
        applyProjection(nextMode);
      });
    }

    document.querySelectorAll("[data-mode]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.mode = btn.dataset.mode;
        updateModeControls();
        renderComparison();
      });
    });

    els["select-pair"].addEventListener("change", (e) => {
      state.pair = e.target.value;
      const hint = PAIR_DEFS[state.pair].surfaceHint;
      if (hint && state.surface !== hint) {
        state.surface = hint;
        syncSurfaceButtons();
      }
      updateModeControls();
      updateTelemetry();
      renderComparison();
      renderHeatmap();
    });

    els["btn-resample"].addEventListener("click", () => {
      state.discrete = !state.discrete;
      els["btn-resample"].setAttribute("aria-pressed", String(state.discrete));
      els["btn-resample"].textContent = state.discrete ? "Grid: discrete" : "Grid: smooth";
      renderComparison();
    });

    els["btn-grid-overlay"].addEventListener("click", () => {
      state.showBounds = !state.showBounds;
      els["btn-grid-overlay"].setAttribute("aria-pressed", String(state.showBounds));
      els["btn-grid-overlay"].textContent = state.showBounds ? "Bounds: on" : "Bounds: off";
      renderComparison();
    });

    els["range-swipe"].addEventListener("input", (e) => {
      state.swipePos = Number(e.target.value) / 100;
      els["val-swipe"].textContent = `${e.target.value}%`;
      renderComparison();
    });

    els["range-blend"].addEventListener("input", (e) => {
      state.blendOpacity = Number(e.target.value) / 100;
      els["val-blend"].textContent = `${e.target.value}%`;
      renderComparison();
    });

    els["btn-flip-layer"].addEventListener("click", () => {
      state.flipShowBase = !state.flipShowBase;
      els["btn-flip-layer"].textContent = state.flipShowBase
        ? "Show CTX overlay (Space)"
        : "Show MOLA layer (Space)";
      renderComparison();
    });

    els["preset-zero"].addEventListener("click", () => setShift(0, 0));
    els["preset-brightness"].addEventListener("click", () => {
      const b = state.activeSurfaces.brightness_vs_hillshade.best_shift;
      state.surface = "brightness_vs_hillshade";
      syncSurfaceButtons();
      setShift(b.dy, b.dx);
    });
    els["preset-edge"].addEventListener("click", () => {
      const b = state.activeSurfaces.edge_vs_slope.best_shift;
      state.surface = "edge_vs_slope";
      syncSurfaceButtons();
      setShift(b.dy, b.dx);
    });

    document.querySelectorAll("[data-surface]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.surface = btn.dataset.surface;
        syncSurfaceButtons();
        updateTelemetry();
        renderHeatmap();
      });
    });

    document.querySelectorAll("[data-nudge-dy]").forEach((btn) => {
      btn.addEventListener("click", () => {
        setShift(state.dy + Number(btn.dataset.nudgeDy), state.dx + Number(btn.dataset.nudgeDx));
      });
    });

    const updateSwipeFromPointer = (clientX) => {
      if (!state.drawBox || state.drawBox.side) return;
      const rect = els["comparison-canvas"].getBoundingClientRect();
      const rel = (clientX - rect.left - state.drawBox.x) / state.drawBox.w;
      state.swipePos = Math.max(0, Math.min(1, rel));
      const pct = Math.round(state.swipePos * 100);
      els["range-swipe"].value = String(pct);
      els["val-swipe"].textContent = `${pct}%`;
      renderComparison();
    };

    els["swipe-handle"].addEventListener("pointerdown", (e) => {
      state.draggingSwipe = true;
      els["swipe-handle"].setPointerCapture(e.pointerId);
    });
    els["swipe-handle"].addEventListener("pointermove", (e) => {
      if (state.draggingSwipe) updateSwipeFromPointer(e.clientX);
    });
    els["swipe-handle"].addEventListener("pointerup", () => { state.draggingSwipe = false; });
    els["swipe-handle"].addEventListener("keydown", (e) => {
      if (e.key === "ArrowLeft") {
        e.preventDefault();
        state.swipePos = Math.max(0, state.swipePos - 0.05);
      } else if (e.key === "ArrowRight") {
        e.preventDefault();
        state.swipePos = Math.min(1, state.swipePos + 0.05);
      } else {
        return;
      }
      const pct = Math.round(state.swipePos * 100);
      els["range-swipe"].value = String(pct);
      els["val-swipe"].textContent = `${pct}%`;
      renderComparison();
    });

    els["comparison-canvas"].addEventListener("pointermove", (e) => {
      state.cursorCell = pointerToCell(e.clientX, e.clientY);
      updateTelemetry();
      renderComparison();
    });
    els["comparison-canvas"].addEventListener("pointerleave", () => {
      state.cursorCell = null;
      updateTelemetry();
      renderComparison();
    });
    els["comparison-canvas"].addEventListener("keydown", (e) => {
      if (e.key === "ArrowUp") { e.preventDefault(); setShift(state.dy - 1, state.dx); }
      else if (e.key === "ArrowDown") { e.preventDefault(); setShift(state.dy + 1, state.dx); }
      else if (e.key === "ArrowRight") { e.preventDefault(); setShift(state.dy, state.dx - 1); }
      else if (e.key === "ArrowLeft") { e.preventDefault(); setShift(state.dy, state.dx + 1); }
      else if (e.key === " " && state.mode === "flip") {
        e.preventDefault();
        els["btn-flip-layer"].click();
      }
    });

    els["heatmap-canvas"].addEventListener("pointerdown", (e) => {
      state.draggingHeatmap = true;
      els["heatmap-canvas"].setPointerCapture(e.pointerId);
      const cell = pointerToHeatmapShift(e.clientX, e.clientY);
      if (cell) setShift(cell.dy, cell.dx);
    });
    els["heatmap-canvas"].addEventListener("pointermove", (e) => {
      const cell = pointerToHeatmapShift(e.clientX, e.clientY);
      if (!cell) return;
      if (state.draggingHeatmap) {
        setShift(cell.dy, cell.dx);
      } else {
        renderHeatmap(cell);
      }
    });
    els["heatmap-canvas"].addEventListener("pointerup", () => { state.draggingHeatmap = false; });
    els["heatmap-canvas"].addEventListener("pointerleave", () => { renderHeatmap(null); });
    els["heatmap-canvas"].addEventListener("keydown", (e) => {
      if (e.key === "ArrowUp") { e.preventDefault(); setShift(state.dy - 1, state.dx); }
      else if (e.key === "ArrowDown") { e.preventDefault(); setShift(state.dy + 1, state.dx); }
      else if (e.key === "ArrowLeft") { e.preventDefault(); setShift(state.dy, state.dx - 1); }
      else if (e.key === "ArrowRight") { e.preventDefault(); setShift(state.dy, state.dx + 1); }
    });

    document.querySelectorAll("[data-tab]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const target = btn.dataset.tab;
        document.querySelectorAll("[data-tab]").forEach((b) => {
          const active = b.dataset.tab === target;
          b.classList.toggle("active", active);
          b.setAttribute("aria-selected", String(active));
        });
        ["context", "capabilities", "sources", "audits"].forEach((id) => {
          document.getElementById(`panel-${id}`).hidden = id !== target;
        });
        if (target === "capabilities") loadCapabilitiesTab();
        if (target === "sources") loadSourcesTab();
      });
    });

    els["btn-fetch-audit"].addEventListener("click", fetchAuditJson);

    window.addEventListener("resize", () => {
      if (state.data) {
        renderComparison();
        renderHeatmap();
      }
    });
  }

  document.addEventListener("DOMContentLoaded", () => {
    cacheEls();
    bindEvents();
    updateModeControls();
    loadDiagnostic();
  });
})();