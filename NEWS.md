# landisR.bda 0.0.0.9019

- ARCH07A2: shared native services and/or boundary coupling updates; see qualification report.

# landisR.bda 0.0.0.9018 (ARCH02A candidate)

- Declare single/multi-agent ordered producer capability. Preserve parameter schedules.
- Dynamic qualification pending.

## 0.0.0.9017 (candidate)

- Offer optional generic `landis_prepare` hook for coupled orchestrators; ordinary Core execution remains lazy. Explicit `bda_prepare_coupling()` disables the hook to prevent double preparation.

# landisR.bda 0.0.0.9016 (integration candidate)

Multi-agent extension: optional internal disturbance commit callback, called after each agent (even without an outbreak) when the caller supplies `simulation$landis_disturbance_commit` and enables the existing detailed request journal. The function receives the pre-agent simulation, post-agent simulation, current agent events, requests and year; it returns the authoritative simulation before the next agent. No succession-package dependency is introduced. The default path has no callback. The C++ mortality, dispersal, schedule and parameter timeline code is unchanged. This candidate is not yet qualified under R.
