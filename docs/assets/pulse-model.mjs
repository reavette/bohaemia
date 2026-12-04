import reference from "./pulse-reference.json" with { type: "json" };

export const referenceTube = Object.freeze(reference.tube);
export const experiment = Object.freeze(reference.experiment);

// Convert scaled fluid velocity to a fraction of wave speed.
const amplitude = referenceTube.peakPressure / (referenceTube.density * referenceTube.waveSpeed ** 2);

export function reflectionCoefficient(loadRatio) {
  return (loadRatio - 1) / (loadRatio + 1);
}

function pulse(phase) {
  if (phase <= 0 || phase >= experiment.pulseDuration) return 0;
  return Math.sin(Math.PI * phase / experiment.pulseDuration) ** 2;
}

function pulseIntegral(phase) {
  const time = Math.max(0, Math.min(phase, experiment.pulseDuration));
  const frequency = 2 * Math.PI / experiment.pulseDuration;
  return (time - Math.sin(frequency * time) / frequency) / 2;
}

function backwardPhase(position, time) {
  return time - (2 - position);
}

export function samplePulse(position, time, reflection) {
  const forward = pulse(time - position);
  const backward = reflection * pulse(backwardPhase(position, time));
  return {
    forward,
    backward,
    pressure: forward + backward,
    velocity: forward - backward,
  };
}

export function particleDisplacement(position, time, reflection) {
  const forward = pulseIntegral(time - position);
  const backward = reflection * pulseIntegral(backwardPhase(position, time));
  return amplitude * (forward - backward);
}
