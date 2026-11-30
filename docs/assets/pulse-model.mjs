export const tube = Object.freeze({
  length: 0.3,
  waveSpeed: 6,
  density: 1060,
  probe: 0.18,
  tracer: 0.12,
  peakPressure: 600,
  pulseDuration: 0.02,
  endTime: 0.12,
});

export function reflectionCoefficient(loadRatio) {
  return (loadRatio - 1) / (loadRatio + 1);
}

function pulse(phase) {
  if (phase <= 0 || phase >= tube.pulseDuration) return 0;
  return tube.peakPressure * Math.sin(Math.PI * phase / tube.pulseDuration) ** 2;
}

function pulseIntegral(phase) {
  const time = Math.max(0, Math.min(phase, tube.pulseDuration));
  const frequency = 2 * Math.PI / tube.pulseDuration;
  return tube.peakPressure * (time - Math.sin(frequency * time) / frequency) / 2;
}

function forwardPhase(position, time) {
  return time - position / tube.waveSpeed;
}

function backwardPhase(position, time) {
  return time - (2 * tube.length - position) / tube.waveSpeed;
}

export function samplePulse(position, time, reflection) {
  const forward = pulse(forwardPhase(position, time));
  const backward = reflection * pulse(backwardPhase(position, time));
  return {
    forward,
    backward,
    pressure: forward + backward,
    velocity: (forward - backward) / (tube.density * tube.waveSpeed),
  };
}

export function particleDisplacement(position, time, reflection) {
  const forward = pulseIntegral(forwardPhase(position, time));
  const backward = reflection * pulseIntegral(backwardPhase(position, time));
  return (forward - backward) / (tube.density * tube.waveSpeed);
}
