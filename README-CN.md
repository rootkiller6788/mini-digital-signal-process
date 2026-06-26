# Mini Digital Signal Processing（迷你数字信号处理）

**从零开始、零依赖的 C 语言实现**，涵盖大学级数字信号处理理论。每个模块对应 MIT（及其他顶尖大学）的一门或多门课程，将教科书中的公式转化为可运行的 C 代码，实现理论与实践的桥接。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|-----------|--------|-------------|
| [mini-discrete-time-signal](mini-discrete-time-signal/) | 卷积、DFT、DTFT/Z 变换、滤波器结构、采样与重构、量化、序列运算 | MIT 6.003, MIT 6.011 |
| [mini-fir-iir-filter](mini-fir-iir-filter/) | FIR 设计（窗函数法、频率采样法、Parks-McClellan）、IIR 设计（双线性变换、冲激不变法）、滤波器结构、稳定性分析、零极点分析 | MIT 6.003, MIT 6.341 |
| [mini-fft-implementation](mini-fft-implementation/) | 基-2 DIT/DIF FFT、分裂基、Goertzel、Bluestein、Rader 算法、快速卷积（重叠相加/保留法）、频谱分析（Welch、周期图） | MIT 6.003, MIT 6.341 |
| [mini-multirate-dsp](mini-multirate-dsp/) | 抽取/插值、多相分解、CIC/半带/Nyquist 滤波器、多级采样率转换、QMF/CQF 滤波器组、音频采样率转换、软件无线电、ΔΣ ADC | MIT 6.341, Stanford EE 264 |
| [mini-spectrum-estimation](mini-spectrum-estimation/) | 经典方法（周期图、Welch、Blackman-Tukey）、参数化方法（Burg、Yule-Walker）、子空间方法（MUSIC、ESPRIT）、多窗谱估计、STFT 语谱图、倒谱分析 | MIT 6.341, MIT 6.432 |
| [mini-wavelet-transform](mini-wavelet-transform/) | CWT、DWT（Haar、Daubechies、Symlet、Coiflet、双正交小波）、滤波器组理论、小波包、小波压缩、小波去噪 | MIT 6.869, Stanford EE 368 |
| [mini-dsp-processor](mini-dsp-processor/) | DSP 寻址模式（循环缓冲区、位反转 AGU）、定点算术（Q 格式）、指令集架构（MAC、零开销循环）、流水线架构、软件流水 | MIT 6.973, UC Berkeley CS152 |
| [mini-audio-speech-dsp](mini-audio-speech-dsp/) | 音频编解码（μ 律、A 律、ADPCM）、LPC、MFCC、基音检测、VAD、WAV 文件 I/O、谱减法、Wiener 滤波、音频 STFT | MIT 6.555, Stanford EE 264 |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`demos/`、`tests/`
- **理论到代码的映射** — 每个模块包含 `docs/` 目录，内有课程对齐说明
- **实用演示程序** — FIR/IIR 滤波器设计器、FFT 频谱分析器、采样率转换器、音频编解码器、小波压缩器等

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-discrete-time-signal
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-digital-signal-process/
├── mini-discrete-time-signal/    # 离散时间信号与系统
├── mini-fir-iir-filter/          # FIR 与 IIR 数字滤波器设计
├── mini-fft-implementation/      # FFT 算法与实现
├── mini-multirate-dsp/           # 多采样率信号处理
├── mini-spectrum-estimation/     # 频谱估计与分析
├── mini-wavelet-transform/       # 小波变换与应用
├── mini-dsp-processor/           # DSP 处理器架构
└── mini-audio-speech-dsp/        # 音频与语音信号处理
```

## 许可证

MIT
