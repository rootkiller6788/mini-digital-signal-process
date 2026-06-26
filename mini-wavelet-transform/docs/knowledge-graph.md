# Wavelet Transform - Knowledge Graph

## L1: Definitions
- Wavelet family types (Haar, Daubechies, Symlet, Coiflet, Biorthogonal, Mexican Hat, Morlet)
- Transform modes (DWT, IDWT, CWT, SWT, Lifting, Packet)
- Boundary extension methods (Zero-pad, Periodic, Symmetric, Constant, Spline)
- Threshold types (Hard, Soft, Semi-soft, Garrote, Firm, SCAD)
- Compression types (EZW, SPIHT, Run-length, Threshold)
- Filter bank structure (analysis/synthesis h/g filters)
- DWT/CWT/Packet/Denoising/Compression/2D config structures
- Signal and metrics structures

## L2: Core Concepts
- Haar basis functions: piecewise-constant approximation
- Multiresolution analysis: nested subspaces V_j and W_j
- Time-frequency analysis via CWT scalogram
- Perfect reconstruction condition
- Energy compaction in wavelet domain
- Sparsity of wavelet representations
- Filter bank interpretation of DWT

## L3: Math Structures
- Convolution with decimation (Mallat algorithm)
- Upsampling + convolution (reconstruction)
- Daubechies polynomial construction (spectral factorization)
- QMF (Quadrature Mirror Filter) relationship
- Tensor product for 2D wavelet transform
- Shannon entropy and log-energy entropy
- MAD (Median Absolute Deviation) for robust statistics
- Frequency response of wavelet filters

## L4: Fundamental Laws
- Admissibility condition: C_psi < infinity
- Perfect reconstruction: H(z)H_tilde(z) + G(z)G_tilde(z) = 2
- Double-shift orthogonality: sum_k h[k]h[k+2n] = delta_{0,n}
- Vanishing moments: sum_n (-1)^n n^k h[n] = 0
- Daubechies theorem: existence of compactly supported orthogonal wavelets
- Universal threshold optimality: T = sigma*sqrt(2*log(N))
- Half-band condition: |m_0(omega)|^2 + |m_0(omega+pi)|^2 = 1

## L5: Algorithms
- Haar forward/inverse DWT (1D and 2D)
- Mallat filter bank DWT/IDWT
- Multi-level decomposition
- Daubechies cascade algorithm
- Stationary (undecimated) wavelet transform
- Wavelet packet full decomposition
- Best basis selection (Coifman-Wickerhauser DP)
- Threshold functions: hard, soft, semi-soft, Garrote, firm, SCAD
- Noise estimation via MAD
- Universal and level-dependent threshold computation

## L6: Canonical Problems
- Signal denoising: wavelet shrinkage
- Edge detection: Haar detail coefficient analysis
- 2D image decomposition: LL/LH/HL/HH subbands
- Compression via thresholding and quantization
- Perfect reconstruction verification

## L7: Applications
- Signal denoising pipeline (example_denoise.c)
- 2D image wavelet transform (example_image_2d.c)

## L8: Advanced Topics
- Cross-validation for optimal threshold selection

## L9: Research Frontiers
- Documented in course-tree.md: connections to compressed sensing, deep learning wavelets