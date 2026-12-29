# Shared atomic-level covariance and frequency-estimator uncertainty

**Status: mathematical supplement, not empirical recalibration.** Supplements the existing atomic-signature audit [PR #14](https://github.com/rickyjreyes/NIST/pull/14) and the historical Fe II correlated-null investigations. It does not revisit any sealed list, run a new blind evaluation, change the canonical scanner, or revise the recorded Fe II or survey verdicts.

## 1. Covariance induced by shared energy levels

Let \(E=(E_1,\dots,E_L)^\top\) denote measured/estimated atomic levels. A transition between levels \(i\) and \(j\) has wavenumber \(\nu_{ij}=E_j-E_i>0\) after choosing the upward orientation. Introduce the signed transition-versus-level incidence matrix \(B\), with one \(-1\) at its lower level and one \(+1\) at its upper level per transition. The vector of line wavenumbers is \(\nu=BE+\epsilon\).

For centered level errors of covariance \(\Sigma_E\), independent of additional transition-measurement error \(\epsilon\) with covariance \(\Sigma_\epsilon\), the **exact linear covariance** is
\[
\boxed{\Sigma_\nu=B\Sigma_EB^\top+\Sigma_\epsilon}.
\]
For sufficiently small errors relative to strictly positive \(\nu_r\), delta propagation for \(\ell_r=\ln\nu_r\) yields
\[
\Sigma_{\ell}\simeq D\Sigma_\nu D,\qquad D_{rr}=\nu_r^{-1}.
\]
These are uncertainty-propagation identities for **line positions**. They do not, on their own, describe the correlations of spectral line **occurrence counts**, physical multiplet clustering, catalogue omissions or source-dependent selection. A realistic null for the latter must model the energy-level graph, transition rules and catalogue construction.

For three levels \((0,1,3)\) and transitions \(0\to1\), \(1\to2\), \(0\to2\), with independent unit-variance level errors and no additional line measurement noise, the implied covariance is
\[
\Sigma_\nu=\begin{pmatrix}
2&-1&1\\-1&2&1\\1&1&2
\end{pmatrix},
\]
which is singular because the third transition is the sum of the first two. Treating three transition positions as independent would discard this exact constraint.

## 2. Consequences for frequency estimates

A marginal or bootstrap uncertainty of \(k\) is only meaningful relative to a stated stochastic model of the observed line list and its collection process. Resampling individual lines iid breaks shared-level relationships and can make uncertainty artificially small.

For candidate period \(k>0\), the list's log-phase sum \(C(k)=\sum_r w_r\exp(ik\ell_r)\) has derivative
\[
C'(k)=i\sum_r w_r\ell_r\exp(ik\ell_r),
\]
for fixed weights and fixed observed \(\ell_r\). At nearly tied peaks, the argmax \(\widehat k\) is nonregular and its bootstrap distribution can be multimodal. Report the complete peak/region distribution rather than a single Gaussian standard error. If amplitude is zero, the phase and a frequency of a sinusoidal fit are not identifiable.

A defensible future estimator audit should reconstruct entire synthetic catalogues from a **documented** hierarchy: levels and their uncertainties; allowed transitions and shared levels; line strengths and discovery/completeness; source-specific systematics; baseline and scan procedure; then the **identical frozen scanner**. Calibrate selection of the *maximum over k*, source and spectral-list family when appropriate. Such a hierarchy requires additional evidence before being called calibrated.

For score contributions \(U_g\) from **independent** clusters and Hessian \(H\), the usual cluster-robust sandwich is
\[
\widehat{\operatorname{Cov}}(\widehat\theta)=H^{-1}\left(\sum_g U_gU_g^\top\right)H^{-1},
\]
subject to the regularity and enough-independent-clusters assumptions. **Do not** use this estimator when clusters overlap through shared energy levels or common calibration sources. Connected components of the transition-level graph may collapse to too few independent clusters; then report non-identification or seek an explicit parametric hierarchical model.

## 3. Existing results and unresolved gates

The Fe II 20-million-trial Poisson result is conditional on a null already found inadequate; its 5.327-sigma figure cannot be promoted to evidence of a WCT-specific mechanism. The corresponding correlated-background results, source-dominance observations and negative blind results stay unchanged.

This supplement establishes exact algebraic dependencies but **does not estimate** a new Fe II standard error, coverage probability, or spectral significance. Those require verified line-to-level mapping, uncertainty metadata, source correlations and a validated generative model. A useful next empirical deliverable is a matched source-aware/level-aware resampling experiment on **previously examined** spectra, with full pipeline recovery and power.

The self-contained `shared_level_covariance_check.py` demonstrates the matrix identities on synthetic levels only; it neither opens new NIST spectra nor changes any frozen prediction.
