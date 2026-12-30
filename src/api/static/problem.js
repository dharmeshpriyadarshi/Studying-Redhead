(() => {
  "use strict";

  const reducedMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  const state = {
    data: null,
    rows: 0,
    cols: 0,
    canvases: {},
    activeBeat: 1,
    beat2Mode: "edge",
    beat2Blend: 1,
    beat3Target: 1,
    beat3Progress: 0,
    rafId: null,
  };

  function decodeBase64Bytes(b64) {
    const bin = atob(b64);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i += 1) {
      out[i] = bin.charCodeAt(i);
    }
    return out;
  }

  function colorMolaHypsometric(v) {
    const t = v / 255;
    const stops = [
      [0.0, [24, 38, 44]],
      [0.38, [68, 130, 140]],
      [0.70, [172, 114, 78]],
      [1.0, [242, 214, 182]],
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
    return [242, 214, 182];
  }

  function buildRasterCanvas(bytes, rows, cols, mode) {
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
        if (mode === "mola_elev") {
          const [rr, gg, bb] = colorMolaHypsometric(v);
          d[p] = rr; d[p + 1] = gg; d[p + 2] = bb; d[p + 3] = 255;
        } else if (mode === "cyan_edge") {
          const boost = Math.min(255, Math.round(v * 1.18));
          d[p] = Math.round(boost * 0.42);
          d[p + 1] = Math.round(boost * 0.72);
          d[p + 2] = Math.round(boost * 0.76);
          d[p + 3] = 255;
        } else if (mode === "amber_edge") {
          const boost = Math.min(255, Math.round(v * 1.25));
          d[p] = 229;
          d[p + 1] = 160;
          d[p + 2] = 75;
          d[p + 3] = boost;
        } else {
          d[p] = v; d[p + 1] = v; d[p + 2] = v; d[p + 3] = 255;
        }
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
    const u = norm;
    const peak = [217, 104, 58];
    return `rgb(${Math.round(base[0] + (peak[0] - base[0]) * u)}, ${Math.round(base[1] + (peak[1] - base[1]) * u)}, ${Math.round(base[2] + (peak[2] - base[2]) * u)})`;
  }

  function getCorrAt(surf, dy, dx) {
    const iy = surf.shifts.indexOf(dy);
    const ix = surf.shifts.indexOf(dx);
    if (iy < 0 || ix < 0) return surf.zero_shift_corr;
    return surf.grid[iy][ix];
  }

  function renderStoryStage() {
    const canvas = document.getElementById("story-canvas");
    if (!canvas || !state.data) return;

    const shell = canvas.parentElement;
    const w = Math.max(280, shell.clientWidth || 640);
    const h = Math.max(380, Math.min(540, Math.round(w * 0.78)));
    const dpr = Math.min(window.devicePixelRatio || 1, 2);

    canvas.style.width = `${w}px`;
    canvas.style.height = `${h}px`;
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);

    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    ctx.fillStyle = "#0C0B0A";
    ctx.fillRect(0, 0, w, h);

    const aspect = state.cols / state.rows;
    const pad = 20;

    if (state.activeBeat === 1) {
      drawBeat1Sharpness(ctx, w, h, pad, aspect);
    } else if (state.activeBeat === 2) {
      drawBeat2AlbedoVsEdges(ctx, w, h, pad, aspect);
    } else {
      drawBeat3Drift(ctx, w, h, pad, aspect);
    }
  }

  function drawBeat1Sharpness(ctx, w, h, pad, aspect) {
    const gap = 16;
    const availW = (w - pad * 2 - gap) / 2;
    const availH = h - pad * 2 - 28;
    let paneH = Math.min(availH, availW / aspect);
    let paneW = paneH * aspect;
    if (paneW > availW) {
      paneW = availW;
      paneH = paneW / aspect;
    }

    const topY = Math.round((h - paneH - 24) / 2);
    const totalPairW = paneW * 2 + gap;
    const leftX = Math.round((w - totalPairW) / 2);
    const rightX = Math.round(leftX + paneW + gap);

    ctx.save();
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(state.canvases.ctx_brightness, leftX, topY, paneW, paneH);
    ctx.strokeStyle = "rgba(229, 160, 75, 0.55)";
    ctx.lineWidth = 1;
    ctx.strokeRect(leftX + 0.5, topY + 0.5, paneW - 1, paneH - 1);
    ctx.restore();

    ctx.save();
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(state.canvases.mola_elevation, rightX, topY, paneW, paneH);
    ctx.strokeStyle = "rgba(108, 180, 188, 0.22)";
    ctx.lineWidth = 0.75;
    for (let c = 8; c < state.cols; c += 8) {
      const gx = rightX + (c / state.cols) * paneW;
      ctx.beginPath(); ctx.moveTo(gx, topY); ctx.lineTo(gx, topY + paneH); ctx.stroke();
    }
    for (let r = 8; r < state.rows; r += 8) {
      const gy = topY + (r / state.rows) * paneH;
      ctx.beginPath(); ctx.moveTo(rightX, gy); ctx.lineTo(rightX + paneW, gy); ctx.stroke();
    }
    ctx.strokeStyle = "rgba(108, 180, 188, 0.55)";
    ctx.lineWidth = 1;
    ctx.strokeRect(rightX + 0.5, topY + 0.5, paneW - 1, paneH - 1);
    ctx.restore();

    // Scale callout inset
    const boxW = Math.min(204, w * 0.44);
    const boxH = 66;
    const bx = Math.round(w - boxW - 14);
    const by = Math.round(h - boxH - 14);
    ctx.save();
    ctx.fillStyle = "rgba(18, 17, 16, 0.92)";
    ctx.strokeStyle = "rgba(242, 236, 228, 0.24)";
    ctx.lineWidth = 1;
    ctx.fillRect(bx, by, boxW, boxH);
    ctx.strokeRect(bx + 0.5, by + 0.5, boxW - 1, boxH - 1);

    ctx.strokeStyle = "#6CB4BC";
    ctx.fillStyle = "rgba(108, 180, 188, 0.14)";
    ctx.fillRect(bx + 12, by + 13, 38, 38);
    ctx.strokeRect(bx + 12.5, by + 13.5, 37, 37);
    ctx.fillStyle = "#E5A04B";
    ctx.fillRect(bx + 29, by + 30, 3, 3);

    ctx.fillStyle = "#F2ECE4";
    ctx.font = '500 11.5px "IBM Plex Mono", Consolas, monospace';
    ctx.fillText("1 MOLA cell = 463 m", bx + 58, by + 27);
    ctx.fillStyle = "#E5A04B";
    ctx.fillText("1 CTX dot = 5.6 m", bx + 58, by + 45);
    ctx.restore();

    ctx.fillStyle = "#E5A04B";
    ctx.font = '500 11.5px "IBM Plex Mono", Consolas, monospace';
    ctx.fillText("MRO CTX PHOTO (SHRUNK 82.4x)", leftX, topY + paneH + 18);
    ctx.fillStyle = "#6CB4BC";
    ctx.fillText("MOLA 3D ELEVATION", rightX, topY + paneH + 18);

    document.getElementById("stage-caption").textContent =
      "Both instruments co-sampled onto the same 101\u00d779 Martian grid. Notice how coarse the 463 m laser grid is beside the 5.6 m camera.";
    document.getElementById("stage-readout").textContent =
      `${state.rows}\u00d7${state.cols} grid \u00b7 ${state.data.terrain_stats.relief_km.toFixed(3)} km relief`;
  }

  function drawBeat2AlbedoVsEdges(ctx, w, h, pad, aspect) {
    const availW = w - pad * 2;
    const availH = h - pad * 2 - 26;
    let imgH = Math.min(availH, availW / aspect);
    let imgW = imgH * aspect;
    if (imgW > availW) {
      imgW = availW;
      imgH = imgW / aspect;
    }
    const ox = Math.round((w - imgW) / 2);
    const oy = Math.round((h - imgH - 20) / 2);
    const t = state.beat2Blend;

    if (t < 0.99) {
      ctx.save();
      ctx.globalAlpha = 1 - t;
      ctx.imageSmoothingEnabled = false;
      ctx.drawImage(state.canvases.mola_hillshade, ox, oy, imgW, imgH);
      ctx.globalAlpha = (1 - t) * 0.56;
      ctx.drawImage(state.canvases.ctx_brightness, ox, oy, imgW, imgH);
      ctx.restore();
    }

    if (t > 0.01) {
      ctx.save();
      ctx.globalAlpha = t;
      ctx.imageSmoothingEnabled = false;
      ctx.drawImage(state.canvases.mola_edge_cyan, ox, oy, imgW, imgH);
      ctx.globalCompositeOperation = "screen";
      ctx.globalAlpha = t * 0.92;
      ctx.drawImage(state.canvases.ctx_edge_amber, ox, oy, imgW, imgH);
      ctx.restore();
    }

    ctx.strokeStyle = "rgba(242, 236, 228, 0.24)";
    ctx.lineWidth = 1;
    ctx.strokeRect(ox + 0.5, oy + 0.5, imgW - 1, imgH - 1);

    const rawC = state.data.correlations.brightness_vs_hillshade.zero_shift_corr;
    const edgeC = state.data.correlations.edge_vs_slope.zero_shift_corr;
    ctx.font = '500 11.5px "IBM Plex Mono", Consolas, monospace';
    if (t > 0.5) {
      ctx.fillStyle = "#6CB4BC";
      ctx.fillText("CYAN: MOLA SLOPES", ox, oy + imgH + 18);
      ctx.fillStyle = "#E5A04B";
      ctx.fillText("AMBER: CTX RIDGES", ox + Math.min(175, imgW * 0.5), oy + imgH + 18);
      document.getElementById("stage-caption").textContent =
        "Edge gradients ignore flat dark sand and isolate true Martian crater rims and slopes.";
      document.getElementById("stage-readout").textContent =
        `Zero-shift edge corr +${edgeC.toFixed(4)} (up from +${rawC.toFixed(4)})`;
    } else {
      ctx.fillStyle = "#BFB7AC";
      ctx.fillText("RAW CTX BRIGHTNESS OVER MOLA HILLSHADE", ox, oy + imgH + 18);
      document.getElementById("stage-caption").textContent =
        "In raw brightness mode, dark basalt sand mimics shadow and weakens correlation.";
      document.getElementById("stage-readout").textContent =
        `Zero-shift brightness corr +${rawC.toFixed(4)}`;
    }
  }

  function drawBeat3Drift(ctx, w, h, pad, aspect) {
    const edgeSurf = state.data.correlations.edge_vs_slope;
    const bestDy = edgeSurf.best_shift.dy;
    const bestDx = edgeSurf.best_shift.dx;

    const p = state.beat3Progress;
    const eased = 1 - Math.pow(1 - p, 3);
    const curDy = bestDy * eased;
    const curDx = bestDx * eased;

    const availW = w - pad * 2;
    const availH = h - pad * 2 - 26;
    let imgH = Math.min(availH, availW / aspect);
    let imgW = imgH * aspect;
    if (imgW > availW) {
      imgW = availW;
      imgH = imgW / aspect;
    }

    const hasSideInset = w >= 540;
    const ox = hasSideInset ? Math.max(pad, Math.round((w - imgW - 156) / 2)) : Math.round((w - imgW) / 2);
    const oy = Math.round((h - imgH - 18) / 2);

    const cellW = imgW / state.cols;
    const cellH = imgH / state.rows;
    const shiftPxX = -curDx * cellW;
    const shiftPxY = curDy * cellH;

    ctx.save();
    ctx.beginPath();
    ctx.rect(ox, oy, imgW, imgH);
    ctx.clip();
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(state.canvases.mola_edge_cyan, ox, oy, imgW, imgH);

    ctx.globalCompositeOperation = "screen";
    ctx.globalAlpha = 0.95;
    ctx.drawImage(state.canvases.ctx_edge_amber, ox + shiftPxX, oy + shiftPxY, imgW, imgH);

    if (Math.abs(shiftPxX) > 0.5 || Math.abs(shiftPxY) > 0.5) {
      ctx.globalCompositeOperation = "source-over";
      ctx.strokeStyle = "#D9683A";
      ctx.setLineDash([5, 4]);
      ctx.lineWidth = 1.5;
      ctx.strokeRect(ox + shiftPxX + 0.5, oy + shiftPxY + 0.5, imgW - 1, imgH - 1);
    }
    ctx.restore();

    ctx.strokeStyle = "rgba(108, 180, 188, 0.55)";
    ctx.lineWidth = 1;
    ctx.strokeRect(ox + 0.5, oy + 0.5, imgW - 1, imgH - 1);

    const cx0 = ox + imgW * 0.5;
    const cy0 = oy + imgH * 0.5;
    const cx1 = cx0 + shiftPxX;
    const cy1 = cy0 + shiftPxY;
    ctx.save();
    ctx.fillStyle = "#121110";
    ctx.beginPath();
    ctx.arc(cx0, cy0, 4, 0, Math.PI * 2);
    ctx.fill();
    ctx.strokeStyle = "#6CB4BC";
    ctx.lineWidth = 1.5;
    ctx.stroke();

    if (Math.hypot(cx1 - cx0, cy1 - cy0) > 2) {
      ctx.strokeStyle = "#E5A04B";
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.moveTo(cx0, cy0);
      ctx.lineTo(cx1, cy1);
      ctx.stroke();
      ctx.fillStyle = "#E5A04B";
      ctx.beginPath();
      ctx.arc(cx1, cy1, 4, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.restore();

    const hmSize = hasSideInset ? 128 : 96;
    const hmX = hasSideInset ? ox + imgW + 20 : w - hmSize - 14;
    const hmY = hasSideInset ? oy + Math.round((imgH - hmSize) / 2) - 8 : oy + imgH - hmSize - 10;
    drawMiniHeatmapInset(ctx, edgeSurf, hmX, hmY, hmSize, Math.round(curDy), Math.round(curDx));

    const rDy = Math.round(curDy);
    const rDx = Math.round(curDx);
    const curCorr = getCorrAt(edgeSurf, rDy, rDx);
    const curKm = Math.hypot(curDy, curDx) * state.data.grid_dimensions.mola_scale_km_per_px;

    ctx.fillStyle = "#E5A04B";
    ctx.font = '500 11.5px "IBM Plex Mono", Consolas, monospace';
    ctx.fillText(`SHIFT (${rDy >= 0 ? "+" : ""}${rDy}, ${rDx >= 0 ? "+" : ""}${rDx})  ~${curKm.toFixed(2)} km`, ox, oy + imgH + 17);

    document.getElementById("stage-caption").textContent =
      "Watch the amber CTX ridges slide onto the cyan MOLA slopes as the crosshair tracks the 17\u00d717 peak.";
    document.getElementById("stage-readout").textContent =
      `Corr +${curCorr.toFixed(4)} \u00b7 ~${curKm.toFixed(2)} km shift`;
  }

  function drawMiniHeatmapInset(ctx, surf, x, y, size, curDy, curDx) {
    const n = surf.shifts.length;
    let maxAbs = 0.28;
    for (const row of surf.grid) {
      for (const v of row) {
        if (Math.abs(v) > maxAbs) maxAbs = Math.abs(v);
      }
    }
    const domain = Math.ceil(maxAbs * 20) / 20;
    const cell = size / n;

    ctx.save();
    ctx.fillStyle = "rgba(18, 17, 16, 0.94)";
    ctx.fillRect(x - 8, y - 22, size + 16, size + 42);
    ctx.strokeStyle = "rgba(242, 236, 228, 0.22)";
    ctx.lineWidth = 1;
    ctx.strokeRect(x - 7.5, y - 21.5, size + 15, size + 41);

    ctx.fillStyle = "#BFB7AC";
    ctx.font = '500 10.5px "IBM Plex Mono", Consolas, monospace';
    ctx.fillText("17x17 SURFACE", x, y - 8);

    for (let ry = 0; ry < n; ry += 1) {
      for (let cx = 0; cx < n; cx += 1) {
        ctx.fillStyle = heatmapColor(surf.grid[ry][cx], domain);
        ctx.fillRect(x + cx * cell, y + ry * cell, Math.ceil(cell), Math.ceil(cell));
      }
    }

    const zIdx = surf.shifts.indexOf(0);
    if (zIdx >= 0) {
      ctx.strokeStyle = "rgba(242, 236, 228, 0.35)";
      ctx.lineWidth = 1;
      const zc = (zIdx + 0.5) * cell;
      ctx.beginPath();
      ctx.moveTo(x + zc, y); ctx.lineTo(x + zc, y + size);
      ctx.moveTo(x, y + zc); ctx.lineTo(x + size, y + zc);
      ctx.stroke();
    }

    const aY = surf.shifts.indexOf(curDy);
    const aX = surf.shifts.indexOf(curDx);
    if (aY >= 0 && aX >= 0) {
      ctx.strokeStyle = "#121110";
      ctx.lineWidth = 2.5;
      ctx.strokeRect(x + aX * cell, y + aY * cell, cell, cell);
      ctx.strokeStyle = "#F2ECE4";
      ctx.lineWidth = 1.25;
      ctx.strokeRect(x + aX * cell, y + aY * cell, cell, cell);
    }

    ctx.fillStyle = "#E5A04B";
    ctx.font = '500 10.5px "IBM Plex Mono", Consolas, monospace';
    ctx.fillText(`peak (${surf.best_shift.dy}, ${surf.best_shift.dx})`, x, y + size + 14);
    ctx.restore();
  }

  function ensureAnimationLoop() {
    if (state.rafId !== null) return;
    const tick = () => {
      let dirty = false;
      const target2 = state.beat2Mode === "edge" ? 1 : 0;
      if (reducedMotion) {
        if (state.beat2Blend !== target2) { state.beat2Blend = target2; dirty = true; }
      } else if (Math.abs(state.beat2Blend - target2) > 0.005) {
        state.beat2Blend += (target2 - state.beat2Blend) * 0.14;
        dirty = true;
      } else if (state.beat2Blend !== target2) {
        state.beat2Blend = target2;
        dirty = true;
      }

      const target3 = state.beat3Target;
      if (reducedMotion) {
        if (state.beat3Progress !== target3) { state.beat3Progress = target3; dirty = true; }
      } else if (Math.abs(state.beat3Progress - target3) > 0.004) {
        state.beat3Progress += (target3 - state.beat3Progress) * 0.085;
        dirty = true;
      } else if (state.beat3Progress !== target3) {
        state.beat3Progress = target3;
        dirty = true;
      }

      if (dirty) {
        renderStoryStage();
        state.rafId = requestAnimationFrame(tick);
      } else {
        state.rafId = null;
      }
    };
    state.rafId = requestAnimationFrame(tick);
  }

  function setActiveBeat(beatNum) {
    if (state.activeBeat === beatNum && state.data) return;
    state.activeBeat = beatNum;

    document.querySelectorAll(".story-beat").forEach((el) => {
      el.classList.toggle("is-active", Number(el.dataset.beat) === beatNum);
    });
    document.querySelectorAll("[data-jump-beat]").forEach((btn) => {
      const isMatch = Number(btn.dataset.jumpBeat) === beatNum;
      btn.classList.toggle("active", isMatch);
      btn.setAttribute("aria-selected", String(isMatch));
    });

    if (beatNum === 3 && !reducedMotion) {
      state.beat3Progress = 0;
      state.beat3Target = 1;
      syncBeat3Buttons();
    }
    renderStoryStage();
    ensureAnimationLoop();
  }

  function syncBeat2Buttons() {
    document.querySelectorAll("[data-beat2-mode]").forEach((b) => {
      const active = b.dataset.beat2Mode === state.beat2Mode;
      b.classList.toggle("active", active);
      b.setAttribute("aria-pressed", String(active));
    });
  }

  function syncBeat3Buttons() {
    document.querySelectorAll("[data-beat3-pos]").forEach((b) => {
      const active = (b.dataset.beat3Pos === "peak" && state.beat3Target === 1) ||
                     (b.dataset.beat3Pos === "zero" && state.beat3Target === 0);
      b.classList.toggle("active", active);
      b.setAttribute("aria-pressed", String(active));
    });
  }

  function escapeHtml(str) {
    return String(str ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  }

  function setStageState(mode, msg) {
    document.getElementById("stage-loading").hidden = mode !== "loading";
    document.getElementById("stage-error").hidden = mode !== "error";
    document.getElementById("stage-empty").hidden = mode !== "empty";
    document.getElementById("story-canvas").hidden = mode !== "ready";
    if (mode === "error" && msg) {
      document.getElementById("stage-error-msg").textContent = msg;
    }
  }

  function hydrateCopyAndLedger(d) {
    const demIouPct = (d.reference_context.dem_outline_iou_none * 100).toFixed(1);
    const demIouFull = (d.reference_context.dem_outline_iou_none * 100).toFixed(2);
    const bSurf = d.correlations.brightness_vs_hillshade;
    const eSurf = d.correlations.edge_vs_slope;
    const edgeKm = eSurf.best_shift_approx_km.radial_km;

    document.getElementById("hero-iou").textContent = `${demIouPct}%`;
    document.getElementById("hero-drift").textContent = `${edgeKm.toFixed(1)} kilometers`;
    document.getElementById("story-product-id").textContent = d.product_id;
    document.getElementById("beat1-grid").textContent = `${d.grid_dimensions.rows} \u00d7 ${d.grid_dimensions.cols}`;
    document.getElementById("beat1-relief").textContent = `${d.terrain_stats.relief_km.toFixed(3)} km`;
    document.getElementById("beat1-ratio").textContent = `${d.grid_dimensions.resolution_ratio_approx}\u00d7`;

    document.getElementById("beat2-sun").textContent =
      `azimuth ${d.illumination_reference.sun_azimuth_deg}\u00b0, elevation ${d.illumination_reference.sun_elevation_deg}\u00b0`;
    document.getElementById("beat2-raw-zero").textContent = `+${bSurf.zero_shift_corr.toFixed(4)}`;
    document.getElementById("beat2-edge-zero").textContent = `+${eSurf.zero_shift_corr.toFixed(4)}`;

    document.getElementById("beat3-iou").textContent = `${demIouFull}%`;
    document.getElementById("beat3-zero").textContent = `+${eSurf.zero_shift_corr.toFixed(4)}`;
    document.getElementById("beat3-peak").textContent = `+${eSurf.best_shift.corr.toFixed(4)}`;
    document.getElementById("beat3-shift").textContent = `dy = ${eSurf.best_shift.dy}, dx = ${eSurf.best_shift.dx}`;
    document.getElementById("beat3-km").textContent = `${edgeKm.toFixed(2)} kilometers`;

    const ledger = d.verification_ledger || [];
    const passed = ledger.filter((x) => x.verified === true).length;
    document.getElementById("verdict-tally").textContent = `${passed} verified \u00b7 ${ledger.length - passed} unverified`;
    document.getElementById("verdict-ledger-list").innerHTML = ledger.map((item) => `
      <li class="verdict-row">
        <span class="status-marker ${item.verified ? "is-verified" : "is-unverified"}">
          <span class="status-glyph" aria-hidden="true">${item.verified ? "\u25a0" : "\u25a1"}</span> ${item.verified ? "VERIFIED" : "UNVERIFIED"}
        </span>
        <div>
          <div class="verdict-label">${escapeHtml(item.label)}</div>
          <div class="verdict-note">${escapeHtml(item.note)}</div>
          <code class="verdict-id">${escapeHtml(item.id)}</code>
        </div>
      </li>
    `).join("");

    const verified = d.ctx_mola_alignment_verified === true;
    const badge = document.getElementById("global-alignment-badge");
    badge.className = `status-marker ${verified ? "is-verified" : "is-unverified"}`;
    badge.innerHTML = `<span class="status-glyph" aria-hidden="true">${verified ? "\u25a0" : "\u25a1"}</span> ${verified ? "VERIFIED" : "UNVERIFIED"}`;
    document.getElementById("stage-live-status").textContent = `Live API \u00b7 ${d.grid_dimensions.rows}\u00d7${d.grid_dimensions.cols}`;
  }

  async function loadAlignmentData() {
    setStageState("loading");
    try {
      const resp = await fetch("/api/v1/audits/ctx_mola_alignment", { cache: "no-store" });
      if (resp.status === 404) {
        setStageState("empty");
        return;
      }
      if (!resp.ok) {
        throw new Error(`HTTP ${resp.status} while querying /api/v1/audits/ctx_mola_alignment`);
      }
      const env = await resp.json();
      const d = env && env.data ? env.data : null;
      if (!d || !d.layers_u8_b64 || !d.grid_dimensions) {
        setStageState("empty");
        return;
      }

      state.data = d;
      state.rows = d.grid_dimensions.rows;
      state.cols = d.grid_dimensions.cols;
      const L = d.layers_u8_b64;
      state.canvases = {
        ctx_brightness: buildRasterCanvas(decodeBase64Bytes(L.ctx_brightness), state.rows, state.cols, "gray"),
        mola_hillshade: buildRasterCanvas(decodeBase64Bytes(L.mola_hillshade), state.rows, state.cols, "gray"),
        mola_elevation: buildRasterCanvas(decodeBase64Bytes(L.mola_elevation), state.rows, state.cols, "mola_elev"),
        mola_edge_cyan: buildRasterCanvas(decodeBase64Bytes(L.mola_edge), state.rows, state.cols, "cyan_edge"),
        ctx_edge_amber: buildRasterCanvas(decodeBase64Bytes(L.ctx_edge), state.rows, state.cols, "amber_edge"),
      };

      hydrateCopyAndLedger(d);
      setStageState("ready");
      renderStoryStage();
    } catch (err) {
      setStageState("error", err && err.message ? err.message : "Failed to load alignment data.");
    }
  }

  function bindEvents() {
    if ("IntersectionObserver" in window) {
      const observer = new IntersectionObserver(
        (entries) => {
          for (const entry of entries) {
            if (entry.isIntersecting) {
              setActiveBeat(Number(entry.target.dataset.beat));
            }
          }
        },
        { rootMargin: "-38% 0px -38% 0px", threshold: 0.05 }
      );
      document.querySelectorAll(".story-beat").forEach((el) => observer.observe(el));
    }

    document.querySelectorAll("[data-jump-beat]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const num = Number(btn.dataset.jumpBeat);
        setActiveBeat(num);
        const target = document.getElementById(`beat-${num}`);
        if (target) {
          target.scrollIntoView({ behavior: reducedMotion ? "auto" : "smooth", block: "center" });
        }
      });
    });

    document.querySelectorAll("[data-beat2-mode]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.beat2Mode = btn.dataset.beat2Mode;
        syncBeat2Buttons();
        setActiveBeat(2);
        ensureAnimationLoop();
      });
    });

    document.querySelectorAll("[data-beat3-pos]").forEach((btn) => {
      btn.addEventListener("click", () => {
        state.beat3Target = btn.dataset.beat3Pos === "peak" ? 1 : 0;
        syncBeat3Buttons();
        setActiveBeat(3);
        ensureAnimationLoop();
      });
    });

    const replayBtn = document.getElementById("btn-replay-drift");
    if (replayBtn) {
      replayBtn.addEventListener("click", () => {
        setActiveBeat(3);
        state.beat3Progress = 0;
        state.beat3Target = 1;
        syncBeat3Buttons();
        ensureAnimationLoop();
      });
    }

    document.getElementById("btn-stage-retry").addEventListener("click", loadAlignmentData);
    window.addEventListener("resize", () => {
      if (state.data) renderStoryStage();
    });
  }

  document.addEventListener("DOMContentLoaded", () => {
    bindEvents();
    loadAlignmentData();
  });
})();