(() => {
  "use strict";

  const canvas = document.getElementById("orbiter-bg");
  if (!canvas) return;
  const ctx = canvas.getContext("2d", { alpha: false });
  if (!ctx) return;

  const reducedMotion = window.matchMedia("(prefers-reduced-motion: reduce)").matches;
  const pageMode = document.body.dataset.orbiterPage || "story";

  const PRESENCE_MAP = {
    hero: 1.0,
    narrative: 0.30,
    quiet: 0.18,
    instrument: 0.16,
    guide_top: 0.21,
    guide_read: 0.15,
  };

  const state = {
    width: window.innerWidth,
    height: window.innerHeight,
    dpr: Math.min(window.devicePixelRatio || 1, 2),

    // Damped cursor gimbal in [-1, 1]
    targetMouseX: 0,
    targetMouseY: 0,
    mouseX: 0,
    mouseY: 0,

    // Damped scroll progress [0, 1] + absolute scroll px
    targetScrollFrac: 0,
    scrollFrac: 0,
    targetHeroExit: 0,
    heroExit: 0,

    // Content-aware presence lerp
    targetPresence: pageMode === "story" ? 1.0 : (pageMode === "instrument" ? 0.16 : 0.21),
    presence: pageMode === "story" ? 1.0 : (pageMode === "instrument" ? 0.16 : 0.21),

    // Gentle orbital time phase (radians / normalized arc progress)
    orbitPhase: 0.22,
    lastTs: 0,
    rafId: null,
    running: false,

    // Pre-computed procedural assets
    stars: [],
    surfaceCanvas: null,
  };

  /* ---------------- Deterministic PRNG & Value Noise ---------------- */
  function mulberry32(seed) {
    let a = seed >>> 0;
    return () => {
      a |= 0;
      a = (a + 0x6d2b79f5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function buildNoiseGrid(size, seed) {
    const rand = mulberry32(seed);
    const grid = new Float32Array(size * size);
    for (let i = 0; i < grid.length; i += 1) {
      grid[i] = rand();
    }
    return grid;
  }

  function sampleGrid(grid, size, x, y) {
    const x0 = ((Math.floor(x) % size) + size) % size;
    const y0 = ((Math.floor(y) % size) + size) % size;
    const x1 = (x0 + 1) % size;
    const y1 = (y0 + 1) % size;
    const fx = x - Math.floor(x);
    const fy = y - Math.floor(y);
    const ux = fx * fx * (3 - 2 * fx);
    const uy = fy * fy * (3 - 2 * fy);
    const v00 = grid[y0 * size + x0];
    const v10 = grid[y0 * size + x1];
    const v01 = grid[y1 * size + x0];
    const v11 = grid[y1 * size + x1];
    const top = v00 + (v10 - v00) * ux;
    const bot = v01 + (v11 - v01) * ux;
    return top + (bot - top) * uy;
  }

  function buildMartianSurfaceTexture() {
    const texSize = 640;
    const off = document.createElement("canvas");
    off.width = texSize;
    off.height = texSize;
    const octx = off.getContext("2d");
    const img = octx.createImageData(texSize, texSize);
    const d = img.data;

    const g1 = buildNoiseGrid(12, 10883);
    const g2 = buildNoiseGrid(24, 20883);
    const g3 = buildNoiseGrid(48, 30883);
    const g4 = buildNoiseGrid(96, 40883);

    // Multi-octave Martian basaltic maria + sienna highlands + dusty ochre ridges
    for (let y = 0; y < texSize; y += 1) {
      const ny = y / texSize;
      for (let x = 0; x < texSize; x += 1) {
        const nx = x / texSize;
        const n1 = sampleGrid(g1, 12, nx * 12, ny * 12);
        const n2 = sampleGrid(g2, 24, nx * 24, ny * 24);
        const n3 = sampleGrid(g3, 48, nx * 48, ny * 48);
        const n4 = sampleGrid(g4, 96, nx * 96, ny * 96);

        // Domain-warped ridge feel
        const fbm = n1 * 0.48 + n2 * 0.27 + n3 * 0.16 + n4 * 0.09;
        const ridge = 1 - Math.abs(n2 * 2 - 1);
        const h = Math.max(0, Math.min(1, fbm * 0.82 + ridge * 0.18));

        // Subtle slope directional shading (Sun from upper-right / ~199.5 deg limb angle)
        const nDx = sampleGrid(g3, 48, (nx + 0.004) * 48, ny * 48) - n3;
        const nDy = sampleGrid(g3, 48, nx * 48, (ny + 0.004) * 48) - n3;
        const slopeLight = (nDx * 0.72 - nDy * 0.68) * 1.65;

        // Warm Martian mineral palette (dark basalt -> iron-oxide sienna -> dusty ochre)
        let r;
        let g;
        let b;
        if (h < 0.38) {
          const u = h / 0.38;
          r = 46 + u * 58;
          g = 24 + u * 28;
          b = 19 + u * 18;
        } else if (h < 0.72) {
          const u = (h - 0.38) / 0.34;
          r = 104 + u * 84;
          g = 52 + u * 44;
          b = 37 + u * 26;
        } else {
          const u = (h - 0.72) / 0.28;
          r = 188 + u * 42;
          g = 96 + u * 48;
          b = 63 + u * 34;
        }

        const shade = 1 + slopeLight * 0.38;
        const idx = (y * texSize + x) * 4;
        d[idx] = Math.max(14, Math.min(242, Math.round(r * shade)));
        d[idx + 1] = Math.max(10, Math.min(182, Math.round(g * shade)));
        d[idx + 2] = Math.max(8, Math.min(138, Math.round(b * shade)));
        d[idx + 3] = 255;
      }
    }
    octx.putImageData(img, 0, 0);

    // Paint subtle authentic impact craters with sunlit rims & dark interior shadows
    const rand = mulberry32(8832006);
    for (let i = 0; i < 42; i += 1) {
      const cx = rand() * texSize;
      const cy = rand() * texSize;
      const rad = 4 + Math.pow(rand(), 2.3) * 34;
      const depth = 0.14 + rand() * 0.22;

      // Shadowed interior bowl
      const bowl = octx.createRadialGradient(
        cx - rad * 0.24, cy + rad * 0.22, rad * 0.08,
        cx, cy, rad
      );
      bowl.addColorStop(0, `rgba(18, 12, 10, ${(depth * 1.15).toFixed(3)})`);
      bowl.addColorStop(0.68, `rgba(26, 16, 13, ${(depth * 0.55).toFixed(3)})`);
      bowl.addColorStop(0.92, `rgba(232, 152, 98, ${(depth * 0.45).toFixed(3)})`);
      bowl.addColorStop(1, "rgba(217, 104, 58, 0)");
      octx.fillStyle = bowl;
      octx.beginPath();
      octx.arc(cx, cy, rad, 0, Math.PI * 2);
      octx.fill();

      // Thin sunlit crescent on upper-right rim
      octx.strokeStyle = `rgba(244, 194, 146, ${(depth * 0.55).toFixed(3)})`;
      octx.lineWidth = Math.max(0.8, rad * 0.06);
      octx.beginPath();
      octx.arc(cx, cy, rad * 0.94, -Math.PI * 0.65, Math.PI * 0.12);
      octx.stroke();
    }

    return off;
  }

  function initStars() {
    const rand = mulberry32(20261230);
    state.stars = [];
    for (let i = 0; i < 68; i += 1) {
      state.stars.push({
        x: rand(),
        y: rand() * 0.85,
        r: 0.45 + rand() * 0.95,
        a: 0.15 + rand() * 0.20,
      });
    }
  }

  function resize() {
    state.width = Math.max(320, window.innerWidth);
    state.height = Math.max(400, window.innerHeight);
    state.dpr = Math.min(window.devicePixelRatio || 1, 2);

    canvas.width = Math.round(state.width * state.dpr);
    canvas.height = Math.round(state.height * state.dpr);
    canvas.style.width = `${state.width}px`;
    canvas.style.height = `${state.height}px`;

    if (reducedMotion) {
      renderFrame();
    }
  }

  function updateScrollTargets() {
    const docH = Math.max(1, document.documentElement.scrollHeight - window.innerHeight);
    const y = Math.max(0, window.scrollY || 0);
    state.targetScrollFrac = Math.min(1, y / docH);

    // Smooth hero-to-flyover transition on Page 1
    const heroH = Math.max(420, window.innerHeight * 0.9);
    state.targetHeroExit = Math.min(1, y / heroH);

    // For /guide, gently ease from top presence (0.21) to calm margin presence (0.15)
    if (pageMode === "guide") {
      const t = Math.min(1, y / 520);
      state.targetPresence = PRESENCE_MAP.guide_top + (PRESENCE_MAP.guide_read - PRESENCE_MAP.guide_top) * t;
    }
  }

  function setupPresenceObserver() {
    if (pageMode === "instrument") {
      state.targetPresence = PRESENCE_MAP.instrument;
      return;
    }
    if (pageMode === "guide") {
      updateScrollTargets();
      return;
    }

    const targets = Array.from(document.querySelectorAll("[data-orbiter-presence]"));
    if (targets.length === 0 || !("IntersectionObserver" in window)) return;

    const visibleMap = new Map();
    const observer = new IntersectionObserver(
      (entries) => {
        for (const entry of entries) {
          visibleMap.set(entry.target, entry.isIntersecting ? entry.intersectionRatio : 0);
        }
        // Pick the highest-priority visible presence section
        let bestEl = null;
        let bestScore = 0;
        for (const [el, ratio] of visibleMap.entries()) {
          if (ratio > bestScore) {
            bestScore = ratio;
            bestEl = el;
          }
        }
        if (bestEl) {
          const key = bestEl.dataset.orbiterPresence;
          if (PRESENCE_MAP[key] !== undefined) {
            state.targetPresence = PRESENCE_MAP[key];
          }
        }
      },
      { threshold: [0, 0.15, 0.35, 0.6, 0.85] }
    );

    targets.forEach((el) => observer.observe(el));
  }

  /* ---------------- Main Orbital Scene Renderer ---------------- */
  function renderFrame() {
    const w = state.width;
    const h = state.height;
    const dpr = state.dpr;
    const p = state.presence;
    const mx = state.mouseX;
    const my = state.mouseY;
    const sf = state.scrollFrac;
    const he = state.heroExit;

    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    // 0. Warm Martian obsidian space base (#121110)
    ctx.fillStyle = "#121110";
    ctx.fillRect(0, 0, w, h);

    // Determine planetary limb geometry per page role + scroll flyover
    const diag = Math.hypot(w, h);
    let radius;
    let cx;
    let cy;
    let sunAngle;

    if (pageMode === "story") {
      // Hero: sweeping sunlit Martian limb diagonally across lower-right viewport
      // Flyover (after hero scroll): gently drifts upward & outward into high-altitude horizon
      radius = diag * (0.92 + he * 0.14);
      cx = w * (0.76 + he * 0.18) + mx * 26;
      cy = h * (0.48 - he * 0.18) + radius * (0.94 - he * 0.04) + my * 18;
      sunAngle = -Math.PI * 0.66 + mx * 0.075 - sf * 0.12;
    } else if (pageMode === "instrument") {
      // Workbench: subtle planetary limb tucked softly in upper-right outer periphery
      radius = diag * 0.72;
      cx = w * 1.08 + radius * 0.54 + mx * 16;
      cy = h * 0.06 - radius * 0.16 + sf * 44 + my * 12;
      sunAngle = Math.PI * 0.78 + mx * 0.05;
    } else {
      // Guide: soft sunlit limb near top-right header receding into calm right-margin arcs
      radius = diag * 0.78;
      cx = w * (1.02 + sf * 0.14) + radius * 0.52 + mx * 18;
      cy = h * (0.12 - sf * 0.24) + my * 12;
      sunAngle = Math.PI * 0.82 + mx * 0.05;
    }

    // 1. Sparse, pinpoint, non-twinkling starfield (slow deep-space parallax)
    const starAlphaScale = Math.max(0.35, Math.min(1.0, 0.35 + p * 0.65));
    for (const s of state.stars) {
      const sx = ((s.x * w - mx * 7) % w + w) % w;
      const sy = ((s.y * h - my * 5 - sf * 24) % h + h) % h;
      const dist = Math.hypot(sx - cx, sy - cy);
      if (dist < radius + 4) continue;
      ctx.fillStyle = `rgba(242, 236, 228, ${(s.a * starAlphaScale).toFixed(3)})`;
      ctx.fillRect(sx, sy, s.r, s.r);
    }

    // Sunlit point on the planetary limb
    const limbX = cx + Math.cos(sunAngle) * radius;
    const limbY = cy + Math.sin(sunAngle) * radius;

    // 2. Delicate dusty peach / sienna atmospheric limb haze (outer scattering)
    const hazeAlpha = Math.max(0.14, p);
    const outerHalo = ctx.createRadialGradient(
      limbX, limbY, radius * 0.02,
      limbX, limbY, radius * 0.62
    );
    outerHalo.addColorStop(0, `rgba(245, 200, 152, ${(0.34 * hazeAlpha).toFixed(3)})`);
    outerHalo.addColorStop(0.24, `rgba(217, 104, 58, ${(0.22 * hazeAlpha).toFixed(3)})`);
    outerHalo.addColorStop(0.55, `rgba(148, 60, 32, ${(0.08 * hazeAlpha).toFixed(3)})`);
    outerHalo.addColorStop(1, "rgba(18, 17, 16, 0)");
    ctx.fillStyle = outerHalo;
    ctx.fillRect(0, 0, w, h);

    // Thin curved atmospheric scattering envelope wrapping the limb
    const ringHalo = ctx.createRadialGradient(cx, cy, radius * 0.96, cx, cy, radius * 1.075);
    ringHalo.addColorStop(0, `rgba(235, 168, 114, ${(0.30 * hazeAlpha).toFixed(3)})`);
    ringHalo.addColorStop(0.32, `rgba(217, 104, 58, ${(0.16 * hazeAlpha).toFixed(3)})`);
    ringHalo.addColorStop(0.68, `rgba(130, 56, 30, ${(0.04 * hazeAlpha).toFixed(3)})`);
    ringHalo.addColorStop(1, "rgba(18, 17, 16, 0)");
    ctx.fillStyle = ringHalo;
    ctx.fillRect(0, 0, w, h);

    // 3. Curved Martian Planetary Disc with Textured Surface & Solar Terminator
    ctx.save();
    ctx.beginPath();
    ctx.arc(cx, cy, radius, 0, Math.PI * 2);
    ctx.clip();

    // Base planetary mineral fill
    ctx.fillStyle = "#191311";
    ctx.fillRect(0, 0, w, h);

    // Draw pre-baked procedural Martian surface relief, gently rotating with scroll & cursor
    if (state.surfaceCanvas) {
      ctx.save();
      ctx.translate(cx, cy);
      ctx.rotate(-0.18 + sf * 0.16 + mx * 0.025);
      ctx.globalAlpha = Math.max(0.24, Math.min(0.95, 0.22 + p * 0.74));
      const drawSpan = radius * 2.12;
      ctx.drawImage(
        state.surfaceCanvas,
        -drawSpan * 0.5,
        -drawSpan * 0.5 + sf * 48,
        drawSpan,
        drawSpan
      );
      ctx.restore();
    }

    // Sunlit diffuse limb illumination (echoing T01 oblique sun angle)
    const sunDiffuse = ctx.createRadialGradient(
      limbX + Math.cos(sunAngle) * radius * 0.04,
      limbY + Math.sin(sunAngle) * radius * 0.04,
      radius * 0.04,
      limbX,
      limbY,
      radius * 0.92
    );
    sunDiffuse.addColorStop(0, `rgba(248, 212, 168, ${(0.42 * hazeAlpha).toFixed(3)})`);
    sunDiffuse.addColorStop(0.22, `rgba(217, 104, 58, ${(0.24 * hazeAlpha).toFixed(3)})`);
    sunDiffuse.addColorStop(0.55, "rgba(120, 48, 24, 0.04)");
    sunDiffuse.addColorStop(1, "rgba(18, 17, 16, 0)");
    ctx.fillStyle = sunDiffuse;
    ctx.fillRect(0, 0, w, h);

    // Realistic Solar Terminator Shadow fading planetary nightside cleanly into obsidian (#121110)
    const termAngle = sunAngle + Math.PI;
    const termX = cx + Math.cos(termAngle) * radius * 0.52;
    const termY = cy + Math.sin(termAngle) * radius * 0.52;
    const terminator = ctx.createRadialGradient(
      limbX, limbY, radius * 0.16,
      termX, termY, radius * 1.04
    );
    terminator.addColorStop(0, "rgba(18, 17, 16, 0)");
    terminator.addColorStop(0.42, "rgba(18, 17, 16, 0.24)");
    terminator.addColorStop(0.72, "rgba(18, 17, 16, 0.84)");
    terminator.addColorStop(1, "rgba(18, 17, 16, 0.98)");
    ctx.fillStyle = terminator;
    ctx.fillRect(0, 0, w, h);

    // Faint latitude / longitude graticule arcs projected over the sunlit planetary face
    const gratAlpha = (0.06 + p * 0.07);
    ctx.strokeStyle = `rgba(242, 236, 228, ${gratAlpha.toFixed(3)})`;
    ctx.lineWidth = 0.75;
    for (let i = -2; i <= 2; i += 1) {
      const rArc = radius * (0.76 + i * 0.055) + (sf * 28 % 32);
      if (rArc <= 0) continue;
      ctx.beginPath();
      ctx.arc(cx, cy, rArc, sunAngle - 0.7, sunAngle + 0.7);
      ctx.stroke();
    }
    for (let j = -3; j <= 3; j += 1) {
      const a = sunAngle + j * 0.14 + sf * 0.08 + mx * 0.015;
      ctx.beginPath();
      ctx.moveTo(cx + Math.cos(a) * radius * 0.62, cy + Math.sin(a) * radius * 0.62);
      ctx.lineTo(cx + Math.cos(a) * radius, cy + Math.sin(a) * radius);
      ctx.stroke();
    }

    // Crisp illuminated atmospheric rim edge
    const rimGrad = ctx.createRadialGradient(limbX, limbY, 0, limbX, limbY, radius * 0.56);
    rimGrad.addColorStop(0, `rgba(252, 224, 188, ${(0.75 * hazeAlpha).toFixed(3)})`);
    rimGrad.addColorStop(0.45, `rgba(217, 104, 58, ${(0.34 * hazeAlpha).toFixed(3)})`);
    rimGrad.addColorStop(1, "rgba(217, 104, 58, 0)");
    ctx.strokeStyle = rimGrad;
    ctx.lineWidth = 2.0;
    ctx.beginPath();
    ctx.arc(cx, cy, radius - 0.8, 0, Math.PI * 2);
    ctx.stroke();

    ctx.restore();

    // 4. Foreground Orbital Mechanics & Minimalist MRO Telemetry Layer (0.08 - 0.22 opacity)
    const orbitAlpha = Math.max(0.08, Math.min(0.22, 0.09 + p * 0.13));
    const orbitRadius = radius + Math.max(36, Math.min(82, diag * 0.048));
    const oCx = cx + mx * 10;
    const oCy = cy + my * 8;

    const arcStart = sunAngle - 0.68;
    const arcEnd = sunAngle + 0.68;

    // Primary orbital trajectory hairline
    ctx.save();
    ctx.strokeStyle = `rgba(242, 236, 228, ${orbitAlpha.toFixed(3)})`;
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.arc(oCx, oCy, orbitRadius, arcStart, arcEnd);
    ctx.stroke();

    // Subtle nadir swath corridor (dashed parallel ground-track envelope)
    const swathRadius = radius + 8;
    ctx.strokeStyle = `rgba(217, 104, 58, ${(orbitAlpha * 0.85).toFixed(3)})`;
    ctx.setLineDash([4, 7]);
    ctx.lineWidth = 0.85;
    ctx.beginPath();
    ctx.arc(oCx, oCy, swathRadius, arcStart + 0.08, arcEnd - 0.08);
    ctx.stroke();
    ctx.setLineDash([]);

    // Orbiting MRO spacecraft marker advancing with scroll + slow steady orbital drift
    const frac = ((state.orbitPhase + sf * 0.42) % 1 + 1) % 1;
    const mroAngle = arcStart + 0.18 + frac * (arcEnd - arcStart - 0.36);
    const mroX = oCx + Math.cos(mroAngle) * orbitRadius;
    const mroY = oCy + Math.sin(mroAngle) * orbitRadius;
    const nadX = cx + Math.cos(mroAngle) * radius;
    const nadY = cy + Math.sin(mroAngle) * radius;

    // Faint nadir pointing ray from spacecraft to Martian surface
    ctx.strokeStyle = `rgba(242, 236, 228, ${(orbitAlpha * 0.72).toFixed(3)})`;
    ctx.lineWidth = 0.75;
    ctx.beginPath();
    ctx.moveTo(mroX, mroY);
    ctx.lineTo(nadX, nadY);
    ctx.stroke();

    // Minimal spacecraft dot + orthogonal gimbal ticks
    const markerAlpha = Math.min(0.65, orbitAlpha * 2.6);
    ctx.fillStyle = `rgba(242, 236, 228, ${markerAlpha.toFixed(3)})`;
    ctx.beginPath();
    ctx.arc(mroX, mroY, 2.2, 0, Math.PI * 2);
    ctx.fill();

    ctx.strokeStyle = `rgba(217, 104, 58, ${markerAlpha.toFixed(3)})`;
    ctx.lineWidth = 0.9;
    ctx.beginPath();
    ctx.moveTo(mroX - 7, mroY); ctx.lineTo(mroX - 3.5, mroY);
    ctx.moveTo(mroX + 3.5, mroY); ctx.lineTo(mroX + 7, mroY);
    ctx.moveTo(mroX, mroY - 7); ctx.lineTo(mroX, mroY - 3.5);
    ctx.moveTo(mroX, mroY + 3.5); ctx.lineTo(mroX, mroY + 7);
    ctx.stroke();

    // Minimal nadir surface tick & faint telemetry coordinate tag
    ctx.strokeStyle = `rgba(217, 104, 58, ${(orbitAlpha * 1.15).toFixed(3)})`;
    ctx.beginPath();
    ctx.arc(nadX, nadY, 3.5, 0, Math.PI * 2);
    ctx.stroke();

    // Faint coordinate ticks along the orbital arc (20.0 deg N / 78.5 deg E)
    if (w >= 760) {
      ctx.font = '400 11px "IBM Plex Mono", Consolas, monospace';
      ctx.fillStyle = `rgba(242, 236, 228, ${(orbitAlpha * 0.95).toFixed(3)})`;
      const latDeg = (20.0 + frac * 0.77).toFixed(2);
      const lonDeg = (78.2 + frac * 0.60).toFixed(2);
      ctx.fillText(`MRO // ${latDeg}\u00b0N ${lonDeg}\u00b0E`, mroX + 12, mroY - 6);
    }

    // Subtle pointer-nudged reference crosshair near the orbital arc (heavily damped, never chasing)
    const retAngle = sunAngle + mx * 0.14;
    const retR = orbitRadius + 16 + my * 10;
    const retX = oCx + Math.cos(retAngle) * retR;
    const retY = oCy + Math.sin(retAngle) * retR;
    ctx.strokeStyle = `rgba(242, 236, 228, ${(orbitAlpha * 0.55).toFixed(3)})`;
    ctx.lineWidth = 0.75;
    ctx.beginPath();
    ctx.moveTo(retX - 5, retY); ctx.lineTo(retX + 5, retY);
    ctx.moveTo(retX, retY - 5); ctx.lineTo(retX, retY + 5);
    ctx.stroke();

    ctx.restore();

    // 5. Content-Aware Adaptive Basalt Scrim (preserves effortless readability on lower-presence bands)
    if (p < 0.95) {
      const veilAlpha = Math.max(0, Math.min(0.62, (1 - p) * 0.62));
      ctx.fillStyle = `rgba(18, 17, 16, ${veilAlpha.toFixed(3)})`;
      ctx.fillRect(0, 0, w, h);
    }

    // On story narrative beats, softly protect the left reading column with a radial vignette
    if (pageMode === "story" && he > 0.05) {
      const leftProtect = ctx.createRadialGradient(
        w * 0.24, h * 0.5, w * 0.05,
        w * 0.24, h * 0.5, w * 0.58
      );
      leftProtect.addColorStop(0, `rgba(18, 17, 16, ${(0.52 * he).toFixed(3)})`);
      leftProtect.addColorStop(1, "rgba(18, 17, 16, 0)");
      ctx.fillStyle = leftProtect;
      ctx.fillRect(0, 0, w, h);
    }
  }

  /* ---------------- 60fps Damped Spacecraft Physics Loop ---------------- */
  function tick(ts) {
    if (!state.running) return;
    if (document.hidden) {
      state.running = false;
      state.rafId = null;
      return;
    }

    const dt = state.lastTs ? Math.min(0.05, (ts - state.lastTs) / 1000) : 0.016;
    state.lastTs = ts;

    // Weighty spacecraft gimbal damping (~0.055)
    const damp = 1 - Math.pow(1 - 0.06, dt * 60);
    state.mouseX += (state.targetMouseX - state.mouseX) * damp;
    state.mouseY += (state.targetMouseY - state.mouseY) * damp;
    state.scrollFrac += (state.targetScrollFrac - state.scrollFrac) * damp;
    state.heroExit += (state.targetHeroExit - state.heroExit) * damp;
    state.presence += (state.targetPresence - state.presence) * damp;

    // Very gentle continuous orbital glide along ground track
    state.orbitPhase = (state.orbitPhase + dt * 0.0065) % 1;

    renderFrame();
    state.rafId = requestAnimationFrame(tick);
  }

  function startLoop() {
    if (reducedMotion || state.running || document.hidden) return;
    state.running = true;
    state.lastTs = 0;
    state.rafId = requestAnimationFrame(tick);
  }

  function stopLoop() {
    state.running = false;
    if (state.rafId !== null) {
      cancelAnimationFrame(state.rafId);
      state.rafId = null;
    }
  }

  function bindEvents() {
    window.addEventListener("resize", resize, { passive: true });
    window.addEventListener("scroll", () => {
      updateScrollTargets();
      if (reducedMotion) {
        state.scrollFrac = state.targetScrollFrac;
        state.heroExit = state.targetHeroExit;
        state.presence = state.targetPresence;
        renderFrame();
      }
    }, { passive: true });

    window.addEventListener("pointermove", (e) => {
      if (reducedMotion) return;
      state.targetMouseX = (e.clientX / Math.max(1, state.width)) * 2 - 1;
      state.targetMouseY = (e.clientY / Math.max(1, state.height)) * 2 - 1;
    }, { passive: true });

    window.addEventListener("pointerleave", () => {
      state.targetMouseX = 0;
      state.targetMouseY = 0;
    }, { passive: true });

    document.addEventListener("visibilitychange", () => {
      if (document.hidden) {
        stopLoop();
      } else {
        startLoop();
      }
    });
  }

  function init() {
    initStars();
    state.surfaceCanvas = buildMartianSurfaceTexture();
    resize();
    updateScrollTargets();
    setupPresenceObserver();
    bindEvents();

    // Sync initial static frame immediately
    state.scrollFrac = state.targetScrollFrac;
    state.heroExit = state.targetHeroExit;
    state.presence = state.targetPresence;
    renderFrame();

    if (!reducedMotion) {
      startLoop();
    }
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();