"use strict";

// Maquette inspiree du tutoriel "How to write an Eulerian Fluid Simulator
// with 200 lines of code" de Ten Minute Physics. Le but est pedagogique :
// advection semi-lagrangienne, correction locale de divergence et obstacle fixe.

const visibleWidth = 320;
const gridWidth = 448;
const gridHeight = 128;
const cellCount = gridWidth * gridHeight;
const outletBufferWidth = gridWidth - visibleWidth;
const overRelaxation = 1.9;

const canvas = document.getElementById("flow-canvas");
const context = canvas.getContext("2d", { alpha: false });
const imageData = context.createImageData(visibleWidth, gridHeight);

const playButton = document.getElementById("play-button");
const resetButton = document.getElementById("reset-button");
const speedSlider = document.getElementById("speed-slider");
const reynoldsSlider = document.getElementById("reynolds-slider");
const radiusSlider = document.getElementById("radius-slider");
const pressureIterationsSlider = document.getElementById("pressure-iterations-slider");
const stepsSlider = document.getElementById("steps-slider");
const viewSelect = document.getElementById("view-select");
const vectorsCheck = document.getElementById("vectors-check");
const smokeCheck = document.getElementById("smoke-check");
const pressureForcesCheck = document.getElementById("pressure-forces-check");

const speedValue = document.getElementById("speed-value");
const reynoldsValue = document.getElementById("reynolds-value");
const radiusValue = document.getElementById("radius-value");
const pressureIterationsValue = document.getElementById("pressure-iterations-value");
const stepsValue = document.getElementById("steps-value");
const reynoldsReadout = document.getElementById("reynolds-readout");
const divergenceReadout = document.getElementById("divergence-readout");
const pressureReadout = document.getElementById("pressure-readout");
const dragReadout = document.getElementById("drag-readout");
const liftReadout = document.getElementById("lift-readout");

let velocityX = new Float32Array(cellCount);
let velocityY = new Float32Array(cellCount);
let previousVelocityX = new Float32Array(cellCount);
let previousVelocityY = new Float32Array(cellCount);
let pressure = new Float32Array(cellCount);
let divergence = new Float32Array(cellCount);
let smoke = new Float32Array(cellCount);
let previousSmoke = new Float32Array(cellCount);
let solid = new Uint8Array(cellCount);

let inletVelocity = Number(speedSlider.value);
let reynoldsVisual = Number(reynoldsSlider.value);
let cylinderRadius = Number(radiusSlider.value);
let pressureIterations = Number(pressureIterationsSlider.value);
let stepsPerFrame = Number(stepsSlider.value);
let cylinderCenterX = Math.floor(visibleWidth * 0.24);
let cylinderCenterY = Math.floor(gridHeight * 0.5);
let time = 0;
let maxDivergence = 0;
let maxPressure = 0;
let pressureColorCenter = 0;
let pressureColorScale = 0.01;
let divergenceColorCenter = 0;
let divergenceColorScale = 0.001;
let vorticityColorScale = 0.055;
let pressureDrag = 0;
let pressureLift = 0;
let pressureQuadrants = {
  NE: { x: 0, y: 0 },
  NW: { x: 0, y: 0 },
  SE: { x: 0, y: 0 },
  SW: { x: 0, y: 0 },
};
let isPlaying = true;
let frameHandle = null;

function index(x, y) {
  return y * gridWidth + x;
}

function clamp(value, minimum, maximum) {
  return Math.max(minimum, Math.min(maximum, value));
}

function updateLabels() {
  speedValue.textContent = inletVelocity.toFixed(3);
  reynoldsValue.textContent = reynoldsVisual.toFixed(0);
  radiusValue.textContent = cylinderRadius.toFixed(0);
  pressureIterationsValue.textContent = pressureIterations.toFixed(0);
  stepsValue.textContent = stepsPerFrame.toFixed(0);
  reynoldsReadout.textContent = `Re visuel = ${reynoldsVisual.toFixed(0)}`;
  divergenceReadout.textContent = `div max = ${maxDivergence.toFixed(3)}`;
  pressureReadout.textContent = `p max = ${maxPressure.toFixed(3)}`;
  dragReadout.textContent = `F_D pression = ${pressureDrag.toFixed(3)}`;
  liftReadout.textContent = `F_L pression = ${pressureLift.toFixed(3)}`;
}

function buildObstacle() {
  solid.fill(0);

  for (let y = 0; y < gridHeight; y += 1) {
    for (let x = 0; x < gridWidth; x += 1) {
      const dx = x - cylinderCenterX;
      const dy = y - cylinderCenterY;
      if (dx * dx + dy * dy <= cylinderRadius * cylinderRadius) {
        solid[index(x, y)] = 1;
      }
    }
  }
}

function initializeSimulation() {
  buildObstacle();
  time = 0;
  maxDivergence = 0;
  maxPressure = 0;
  pressureDrag = 0;
  pressureLift = 0;
  pressureQuadrants = createEmptyQuadrants();

  velocityX.fill(inletVelocity);
  velocityY.fill(0);
  pressure.fill(0);
  divergence.fill(0);
  smoke.fill(0);
  previousSmoke.fill(0);

  for (let node = 0; node < cellCount; node += 1) {
    if (solid[node]) {
      velocityX[node] = 0;
      velocityY[node] = 0;
    }
  }

  injectInletSmoke();
  applyBoundaryConditions();
  updateLabels();
}

function sampleField(field, x, y) {
  const clampedX = clamp(x, 0, gridWidth - 1.001);
  const wrappedY = (y % gridHeight + gridHeight) % gridHeight;
  const x0 = Math.floor(clampedX);
  const y0 = Math.floor(wrappedY);
  const x1 = Math.min(gridWidth - 1, x0 + 1);
  const y1 = (y0 + 1) % gridHeight;
  const tx = clampedX - x0;
  const ty = wrappedY - y0;

  const v00 = field[index(x0, y0)];
  const v10 = field[index(x1, y0)];
  const v01 = field[index(x0, y1)];
  const v11 = field[index(x1, y1)];
  const bottom = v00 * (1 - tx) + v10 * tx;
  const top = v01 * (1 - tx) + v11 * tx;
  return bottom * (1 - ty) + top * ty;
}

function advectVelocity(dt) {
  previousVelocityX.set(velocityX);
  previousVelocityY.set(velocityY);

  for (let y = 0; y < gridHeight; y += 1) {
    for (let x = 0; x < gridWidth; x += 1) {
      const node = index(x, y);
      if (solid[node]) {
        velocityX[node] = 0;
        velocityY[node] = 0;
        continue;
      }

      const backX = x - previousVelocityX[node] * dt;
      const backY = y - previousVelocityY[node] * dt;
      velocityX[node] = sampleField(previousVelocityX, backX, backY);
      velocityY[node] = sampleField(previousVelocityY, backX, backY);
    }
  }
}

function advectSmoke(dt) {
  previousSmoke.set(smoke);

  for (let y = 0; y < gridHeight; y += 1) {
    for (let x = 0; x < gridWidth; x += 1) {
      const node = index(x, y);
      if (solid[node]) {
        smoke[node] = 0;
        continue;
      }

      const backX = x - velocityX[node] * dt;
      const backY = y - velocityY[node] * dt;
      smoke[node] = sampleField(previousSmoke, backX, backY) * 0.997;
    }
  }
}

function diffuseVelocity() {
  const viscosityFactor = clamp(0.11 - reynoldsVisual * 0.00032, 0.018, 0.10);
  previousVelocityX.set(velocityX);
  previousVelocityY.set(velocityY);

  for (let y = 0; y < gridHeight; y += 1) {
    const up = (y - 1 + gridHeight) % gridHeight;
    const down = (y + 1) % gridHeight;
    for (let x = 1; x < gridWidth - 1; x += 1) {
      const node = index(x, y);
      if (solid[node]) {
        continue;
      }

      const left = index(x - 1, y);
      const right = index(x + 1, y);
      const top = index(x, up);
      const bottom = index(x, down);
      const laplaceX =
        previousVelocityX[left] + previousVelocityX[right] + previousVelocityX[top] + previousVelocityX[bottom] -
        4 * previousVelocityX[node];
      const laplaceY =
        previousVelocityY[left] + previousVelocityY[right] + previousVelocityY[top] + previousVelocityY[bottom] -
        4 * previousVelocityY[node];
      velocityX[node] += viscosityFactor * laplaceX;
      velocityY[node] += viscosityFactor * laplaceY;
    }
  }
}

function applyBoundaryConditions() {
  for (let y = 0; y < gridHeight; y += 1) {
    const inlet = index(0, y);
    velocityX[inlet] = inletVelocity;
    velocityY[inlet] = 0;

    const last = index(gridWidth - 1, y);
    const beforeLast = index(gridWidth - 2, y);
    velocityX[last] = velocityX[beforeLast];
    velocityY[last] = velocityY[beforeLast];
    smoke[last] = smoke[beforeLast];
  }

  for (let node = 0; node < cellCount; node += 1) {
    if (solid[node]) {
      velocityX[node] = 0;
      velocityY[node] = 0;
      smoke[node] = 0;
    }
  }
}

function relaxOutletBuffer() {
  for (let y = 0; y < gridHeight; y += 1) {
    for (let x = visibleWidth; x < gridWidth; x += 1) {
      const node = index(x, y);
      const t = (x - visibleWidth) / outletBufferWidth;
      const damping = 0.015 + 0.10 * t * t;
      velocityX[node] = velocityX[node] * (1 - damping) + inletVelocity * damping;
      velocityY[node] *= 1 - damping;
      smoke[node] *= 1 - 0.035 * t;
    }
  }
}

function computeDivergence() {
  maxDivergence = 0;

  for (let y = 0; y < gridHeight; y += 1) {
    const down = (y + 1) % gridHeight;
    for (let x = 1; x < gridWidth - 1; x += 1) {
      const node = index(x, y);
      if (solid[node]) {
        divergence[node] = 0;
        continue;
      }

      const right = index(x + 1, y);
      const bottom = index(x, down);
      const uxRight = solid[right] ? 0 : velocityX[right];
      const uxLeft = solid[node] ? 0 : velocityX[node];
      const uyBottom = solid[bottom] ? 0 : velocityY[bottom];
      const uyTop = solid[node] ? 0 : velocityY[node];
      const value = uxRight - uxLeft + uyBottom - uyTop;
      divergence[node] = value;
      if (x < visibleWidth) {
        maxDivergence = Math.max(maxDivergence, Math.abs(value));
      }
    }
  }
}

function projectVelocity(dt) {
  pressure.fill(0);
  maxPressure = 0;
  maxDivergence = 0;
  const pressureFactor = 1 / Math.max(0.001, dt);

  for (let iteration = 0; iteration < pressureIterations; iteration += 1) {
    for (let y = 0; y < gridHeight; y += 1) {
      const upY = (y - 1 + gridHeight) % gridHeight;
      const downY = (y + 1) % gridHeight;

      for (let x = 1; x < gridWidth - 1; x += 1) {
        const node = index(x, y);
        if (solid[node]) {
          continue;
        }

        const left = index(x - 1, y);
        const right = index(x + 1, y);
        const up = index(x, upY);
        const down = index(x, downY);
        const sLeft = solid[left] ? 0 : 1;
        const sRight = solid[right] ? 0 : 1;
        const sUp = solid[up] ? 0 : 1;
        const sDown = solid[down] ? 0 : 1;
        const activeSides = sLeft + sRight + sUp + sDown;

        if (activeSides === 0) {
          continue;
        }

        const uxLeft = velocityX[node];
        const uxRight = velocityX[right];
        const uyUp = velocityY[node];
        const uyDown = velocityY[down];
        const localDivergence = overRelaxation * (uxRight - uxLeft + uyDown - uyUp);
        const correction = localDivergence / activeSides;

        velocityX[node] += correction * sLeft;
        velocityX[right] -= correction * sRight;
        velocityY[node] += correction * sUp;
        velocityY[down] -= correction * sDown;
        pressure[node] += correction * pressureFactor;
      }
    }
  }

  for (let y = 0; y < gridHeight; y += 1) {
    const down = (y + 1) % gridHeight;
    for (let x = 1; x < gridWidth - 1; x += 1) {
      const node = index(x, y);
      if (x < visibleWidth) {
        const right = index(x + 1, y);
        const bottom = index(x, down);
        const residual = solid[node] ? 0 : velocityX[right] - velocityX[node] + velocityY[bottom] - velocityY[node];
        divergence[node] = residual;
        maxDivergence = Math.max(maxDivergence, Math.abs(residual));
        maxPressure = Math.max(maxPressure, Math.abs(pressure[node]));
      }
    }
  }

  estimatePressureForces();
}

function estimatePressureForces() {
  const quadrants = createEmptyQuadrants();
  const boundarySamples = collectObstacleBoundarySamples();
  const referencePressure = boundarySamples.length > 0
    ? Math.min(...boundarySamples.map((sample) => sample.pressureValue))
    : 0;
  let forceX = 0;
  let forceY = 0;

  for (const sample of boundarySamples) {
    const contactPressure = Math.max(0, sample.pressureValue - referencePressure);
    const contributionX = contactPressure * sample.normalX;
    const contributionY = contactPressure * sample.normalY;
    const quadrant = quadrantForNormal(sample.normalX, sample.normalY);
    quadrants[quadrant].x += contributionX;
    quadrants[quadrant].y += contributionY;
    forceX += contributionX;
    forceY += contributionY;
  }

  pressureDrag = 0.85 * pressureDrag + 0.15 * forceX;
  pressureLift = 0.85 * pressureLift + 0.15 * forceY;
  pressureQuadrants = smoothQuadrants(pressureQuadrants, quadrants, 0.15);
}

function collectObstacleBoundarySamples() {
  const samples = [];

  for (let y = 0; y < gridHeight; y += 1) {
    const up = (y - 1 + gridHeight) % gridHeight;
    const down = (y + 1) % gridHeight;
    for (let x = 1; x < visibleWidth - 1; x += 1) {
      const node = index(x, y);
      if (!solid[node]) {
        continue;
      }

      const neighbors = [
        index(x - 1, y),
        index(x + 1, y),
        index(x, up),
        index(x, down),
      ];
      let pressureSum = 0;
      let fluidNeighbors = 0;

      for (const neighbor of neighbors) {
        if (!solid[neighbor]) {
          pressureSum += pressure[neighbor];
          fluidNeighbors += 1;
        }
      }

      if (fluidNeighbors === 0) {
        continue;
      }

      const dx = x + 0.5 - cylinderCenterX;
      const dy = y + 0.5 - cylinderCenterY;
      const distance = Math.hypot(dx, dy);
      if (distance < 0.001) {
        continue;
      }

      samples.push({
        pressureValue: pressureSum / fluidNeighbors,
        normalX: dx / distance,
        normalY: dy / distance,
      });
    }
  }

  return samples;
}

function createEmptyQuadrants() {
  return {
    NE: { x: 0, y: 0 },
    NW: { x: 0, y: 0 },
    SE: { x: 0, y: 0 },
    SW: { x: 0, y: 0 },
  };
}

function quadrantForNormal(normalX, normalY) {
  if (normalX >= 0 && normalY < 0) {
    return "NE";
  }
  if (normalX < 0 && normalY < 0) {
    return "NW";
  }
  if (normalX >= 0 && normalY >= 0) {
    return "SE";
  }
  return "SW";
}

function smoothQuadrants(previous, current, alpha) {
  const next = createEmptyQuadrants();
  for (const key of Object.keys(next)) {
    next[key].x = (1 - alpha) * previous[key].x + alpha * current[key].x;
    next[key].y = (1 - alpha) * previous[key].y + alpha * current[key].y;
  }
  return next;
}

function injectInletSmoke() {
  if (!smokeCheck.checked) {
    return;
  }

  for (let y = 0; y < gridHeight; y += 1) {
    const stripe = Math.sin(y * 0.19 + time * 0.07) > -0.18 ? 1 : 0.38;
    const verticalBand = Math.abs(y - cylinderCenterY) < gridHeight * 0.28 ? stripe : 0.16;
    for (let x = 0; x < 10; x += 1) {
      smoke[index(x, y)] = Math.max(smoke[index(x, y)], verticalBand);
    }
  }
}

function simulateStep() {
  const dt = 4.2;
  time += 1;
  injectInletSmoke();
  advectVelocity(dt);
  diffuseVelocity();
  applyBoundaryConditions();
  relaxOutletBuffer();
  projectVelocity(dt);
  applyBoundaryConditions();
  relaxOutletBuffer();
  advectSmoke(dt);
  injectInletSmoke();
  applyBoundaryConditions();
}

function colorForSmoke(value) {
  const intensity = clamp(value, 0, 1);
  return colorForRainbowScale(intensity);
}

function colorForSpeed(speed) {
  const normalized = clamp(speed / Math.max(0.001, inletVelocity * 2.4), 0, 1);
  return colorForRainbowScale(normalized);
}

function colorForSigned(value, scale) {
  const normalized = clamp(value / scale, -1, 1);
  return colorForRainbowScale(0.5 + 0.5 * normalized);
}

function colorFromHsv(hue, saturation, value) {
  const chroma = value * saturation;
  const sector = hue * 6;
  const intermediate = chroma * (1 - Math.abs((sector % 2) - 1));
  const offset = value - chroma;
  let red = 0;
  let green = 0;
  let blue = 0;

  if (sector < 1) {
    red = chroma;
    green = intermediate;
  } else if (sector < 2) {
    red = intermediate;
    green = chroma;
  } else if (sector < 3) {
    green = chroma;
    blue = intermediate;
  } else if (sector < 4) {
    green = intermediate;
    blue = chroma;
  } else if (sector < 5) {
    red = intermediate;
    blue = chroma;
  } else {
    red = chroma;
    blue = intermediate;
  }

  return [
    Math.round((red + offset) * 255),
    Math.round((green + offset) * 255),
    Math.round((blue + offset) * 255),
  ];
}

function colorForRainbowScale(normalizedValue) {
  const t = clamp(normalizedValue, 0, 1);
  const hue = (1 - t) * 0.72;
  return colorFromHsv(hue, 0.84, 0.97);
}

function colorForVorticity(x, y) {
  const left = index(Math.max(0, x - 1), y);
  const right = index(Math.min(gridWidth - 1, x + 1), y);
  const up = index(x, (y - 1 + gridHeight) % gridHeight);
  const down = index(x, (y + 1) % gridHeight);
  const dvdx = 0.5 * (velocityY[right] - velocityY[left]);
  const dudy = 0.5 * (velocityX[down] - velocityX[up]);
  return colorForSignedScaled(dvdx - dudy, 0, vorticityColorScale, 0.72);
}

function updateColorScales(mode) {
  if (mode === "pressure") {
    const stats = robustVisibleStats(pressure);
    pressureColorCenter = stats.center;
    pressureColorScale = stats.scale;
  } else if (mode === "divergence") {
    const stats = robustVisibleStats(divergence);
    divergenceColorCenter = stats.center;
    divergenceColorScale = stats.scale;
  } else if (mode === "vorticity") {
    vorticityColorScale = robustVisibleDerivedScale((x, y) => {
      const left = index(Math.max(0, x - 1), y);
      const right = index(Math.min(gridWidth - 1, x + 1), y);
      const up = index(x, (y - 1 + gridHeight) % gridHeight);
      const down = index(x, (y + 1) % gridHeight);
      return 0.5 * (velocityY[right] - velocityY[left]) - 0.5 * (velocityX[down] - velocityX[up]);
    });
  }
}

function robustVisibleStats(field) {
  let sum = 0;
  let count = 0;

  for (let y = 0; y < gridHeight; y += 1) {
    for (let x = 0; x < visibleWidth; x += 1) {
      const node = index(x, y);
      if (!solid[node]) {
        sum += field[node];
        count += 1;
      }
    }
  }

  const center = count > 0 ? sum / count : 0;
  let absoluteDeviationSum = 0;

  for (let y = 0; y < gridHeight; y += 1) {
    for (let x = 0; x < visibleWidth; x += 1) {
      const node = index(x, y);
      if (!solid[node]) {
        absoluteDeviationSum += Math.abs(field[node] - center);
      }
    }
  }

  const meanAbsoluteDeviation = count > 0 ? absoluteDeviationSum / count : 0.001;
  return {
    center,
    scale: Math.max(0.00008, meanAbsoluteDeviation * 3.4),
  };
}

function robustVisibleDerivedScale(valueAt) {
  let absoluteSum = 0;
  let count = 0;

  for (let y = 0; y < gridHeight; y += 1) {
    for (let x = 1; x < visibleWidth - 1; x += 1) {
      const node = index(x, y);
      if (!solid[node]) {
        absoluteSum += Math.abs(valueAt(x, y));
        count += 1;
      }
    }
  }

  const meanAbsoluteValue = count > 0 ? absoluteSum / count : 0.01;
  return Math.max(0.001, meanAbsoluteValue * 3.2);
}

function colorForSignedScaled(value, center, scale, gamma) {
  const normalized = clamp((value - center) / scale, -1, 1);
  const sign = normalized >= 0 ? 1 : -1;
  const emphasized = sign * Math.pow(Math.abs(normalized), gamma);
  return colorForRainbowScale(0.5 + 0.5 * emphasized);
}

function putPixel(pixelIndex, red, green, blue) {
  const data = imageData.data;
  data[pixelIndex] = red;
  data[pixelIndex + 1] = green;
  data[pixelIndex + 2] = blue;
  data[pixelIndex + 3] = 255;
}

function drawField() {
  const mode = viewSelect.value;
  updateColorScales(mode);

  for (let y = 0; y < gridHeight; y += 1) {
    for (let x = 0; x < visibleWidth; x += 1) {
      const node = index(x, y);
      const pixelIndex = 4 * (y * visibleWidth + x);

      if (solid[node]) {
        putPixel(pixelIndex, 8, 10, 12);
      } else if (mode === "smoke") {
        putPixel(pixelIndex, ...colorForSmoke(smoke[node]));
      } else if (mode === "speed") {
        putPixel(pixelIndex, ...colorForSpeed(Math.hypot(velocityX[node], velocityY[node])));
      } else if (mode === "pressure") {
        putPixel(pixelIndex, ...colorForSignedScaled(pressure[node], pressureColorCenter, pressureColorScale, 0.62));
      } else if (mode === "divergence") {
        putPixel(pixelIndex, ...colorForSignedScaled(divergence[node], divergenceColorCenter, divergenceColorScale, 0.62));
      } else {
        putPixel(pixelIndex, ...colorForVorticity(x, y));
      }
    }
  }

  context.putImageData(imageData, 0, 0);
  drawOverlay();
}

function drawOverlay() {
  context.save();
  context.scale(canvas.width / visibleWidth, canvas.height / gridHeight);

  if (vectorsCheck.checked) {
    context.strokeStyle = "rgba(255, 255, 255, 0.54)";
    context.fillStyle = "rgba(255, 255, 255, 0.54)";
    context.lineWidth = 0.75;

    for (let y = 18; y < gridHeight; y += 18) {
      for (let x = 18; x < visibleWidth; x += 22) {
        const node = index(x, y);
        if (solid[node]) {
          continue;
        }
        drawVector(
          x,
          y,
          (velocityX[node] / Math.max(0.001, inletVelocity)) * 5.2,
          (velocityY[node] / Math.max(0.001, inletVelocity)) * 5.2,
          2.1
        );
      }
    }
  }

  context.fillStyle = "#050709";
  context.strokeStyle = "rgba(255, 255, 255, 0.82)";
  context.lineWidth = 1.2;
  context.beginPath();
  context.arc(cylinderCenterX, cylinderCenterY, cylinderRadius, 0, Math.PI * 2);
  context.fill();
  context.stroke();

  if (pressureForcesCheck.checked) {
    drawPressureForceOverlay();
  }

  context.restore();
}

function drawPressureForceOverlay() {
  const colors = {
    NE: "#ffd84d",
    NW: "#47d6ff",
    SE: "#ff6f8a",
    SW: "#b49cff",
  };
  const labels = ["NE", "NW", "SE", "SW"];
  const resultant = { x: 0, y: 0 };
  let largestMagnitude = 0;

  for (const label of labels) {
    const force = pressureQuadrants[label];
    const magnitude = Math.hypot(force.x, force.y);
    largestMagnitude = Math.max(largestMagnitude, magnitude);
    resultant.x += force.x;
    resultant.y += force.y;
  }

  const resultantMagnitude = Math.hypot(resultant.x, resultant.y);
  largestMagnitude = Math.max(largestMagnitude, resultantMagnitude, 0.001);
  const scale = 26 / largestMagnitude;

  context.save();
  context.lineCap = "round";
  context.lineJoin = "round";
  context.font = "6.6px ui-monospace, Menlo, Consolas, monospace";
  context.textAlign = "center";
  context.textBaseline = "middle";

  for (const label of labels) {
    const force = pressureQuadrants[label];
    const drawX = force.x * scale;
    const drawY = force.y * scale;
    drawNamedForceArrow(label, colors[label], drawX, drawY, 2.0, 5.0, 9.0);
  }

  drawNamedForceArrow("F", "#ffffff", resultant.x * scale * 1.15, resultant.y * scale * 1.15, 3.0, 7.0, 11.0);
  context.restore();
}

function drawNamedForceArrow(label, color, dx, dy, shaftWidth, headLength, labelOffset) {
  const length = Math.hypot(dx, dy);
  if (length < 2.0) {
    return;
  }

  const cappedScale = Math.min(1, 32 / length);
  const drawX = dx * cappedScale;
  const drawY = dy * cappedScale;
  const unitX = drawX / Math.hypot(drawX, drawY);
  const unitY = drawY / Math.hypot(drawX, drawY);
  const endX = cylinderCenterX + drawX;
  const endY = cylinderCenterY + drawY;
  const textX = cylinderCenterX + drawX + unitX * labelOffset;
  const textY = cylinderCenterY + drawY + unitY * labelOffset;

  drawOutlinedLineArrow(cylinderCenterX, cylinderCenterY, endX, endY, color, shaftWidth, headLength);

  const metrics = context.measureText(label);
  const paddingX = 2.5;
  const paddingY = 1.8;
  context.fillStyle = "rgba(0, 0, 0, 0.72)";
  context.fillRect(textX - metrics.width / 2 - paddingX, textY - 4.0 - paddingY, metrics.width + 2 * paddingX, 8.0 + 2 * paddingY);
  context.fillStyle = "rgba(255, 255, 255, 0.85)";
  context.fillText(label, textX, textY + 0.55);
  context.fillStyle = color;
  context.fillText(label, textX, textY);
}

function drawOutlinedLineArrow(startX, startY, endX, endY, color, width, headLength) {
  drawLineArrow(startX, startY, endX, endY, "rgba(0, 0, 0, 0.72)", width + 2.4, headLength + 1.6);
  drawLineArrow(startX, startY, endX, endY, color, width, headLength);
}

function drawLineArrow(startX, startY, endX, endY, color, width, headLength) {
  const dx = endX - startX;
  const dy = endY - startY;
  const length = Math.hypot(dx, dy);
  if (length < 0.1) {
    return;
  }

  const angle = Math.atan2(dy, dx);
  const effectiveHeadLength = Math.min(headLength, length * 0.35);

  context.strokeStyle = color;
  context.lineWidth = width;
  context.lineCap = "round";
  context.lineJoin = "round";
  context.beginPath();
  context.moveTo(startX, startY);
  context.lineTo(endX, endY);
  context.lineTo(
    endX - effectiveHeadLength * Math.cos(angle - Math.PI / 6),
    endY - effectiveHeadLength * Math.sin(angle - Math.PI / 6)
  );
  context.moveTo(endX, endY);
  context.lineTo(
    endX - effectiveHeadLength * Math.cos(angle + Math.PI / 6),
    endY - effectiveHeadLength * Math.sin(angle + Math.PI / 6)
  );
  context.stroke();
}

function drawVector(x, y, dx, dy, headSize) {
  const length = Math.hypot(dx, dy);
  if (length < 0.15) {
    return;
  }

  const endX = x + dx;
  const endY = y + dy;
  const unitX = dx / length;
  const unitY = dy / length;
  const normalX = -unitY;
  const normalY = unitX;

  context.beginPath();
  context.moveTo(x, y);
  context.lineTo(endX, endY);
  context.stroke();

  context.beginPath();
  context.moveTo(endX, endY);
  context.lineTo(endX - headSize * unitX + 0.55 * headSize * normalX, endY - headSize * unitY + 0.55 * headSize * normalY);
  context.lineTo(endX - headSize * unitX - 0.55 * headSize * normalX, endY - headSize * unitY - 0.55 * headSize * normalY);
  context.closePath();
  context.fill();
}

function animationLoop() {
  if (!isPlaying) {
    return;
  }

  for (let step = 0; step < stepsPerFrame; step += 1) {
    simulateStep();
  }

  updateLabels();
  drawField();
  frameHandle = requestAnimationFrame(animationLoop);
}

function restartAnimation() {
  if (frameHandle !== null) {
    cancelAnimationFrame(frameHandle);
  }
  initializeSimulation();
  drawField();
  if (isPlaying) {
    frameHandle = requestAnimationFrame(animationLoop);
  }
}

playButton.addEventListener("click", () => {
  isPlaying = !isPlaying;
  playButton.textContent = isPlaying ? "Pause" : "Lecture";
  if (isPlaying) {
    animationLoop();
  }
});

resetButton.addEventListener("click", restartAnimation);

speedSlider.addEventListener("input", () => {
  inletVelocity = Number(speedSlider.value);
  updateLabels();
});

reynoldsSlider.addEventListener("input", () => {
  reynoldsVisual = Number(reynoldsSlider.value);
  updateLabels();
});

radiusSlider.addEventListener("input", () => {
  cylinderRadius = Number(radiusSlider.value);
  restartAnimation();
});

pressureIterationsSlider.addEventListener("input", () => {
  pressureIterations = Number(pressureIterationsSlider.value);
  updateLabels();
});

stepsSlider.addEventListener("input", () => {
  stepsPerFrame = Number(stepsSlider.value);
  updateLabels();
});

viewSelect.addEventListener("change", drawField);
vectorsCheck.addEventListener("change", drawField);
smokeCheck.addEventListener("change", drawField);
pressureForcesCheck.addEventListener("change", drawField);

initializeSimulation();
drawField();
animationLoop();
