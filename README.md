# Explodev

Stellar Structure and Evolution Software

恒星结构与演化计算软件

Developed by Gaouin gazar（天柱大將軍雅王院司）

Official Website | 官方网站

⸻

Overview | 项目概述

Explodev is a one-dimensional stellar structure and evolution code independently developed as a personal project by a stellar physics enthusiast.

The software computes the internal structure and temporal evolution of stars through the numerical solution of stellar structure, energy transport, nuclear burning, and chemical evolution equations, rather than relying on interpolation or empirical fitting of precomputed evolutionary tracks.

The project focuses on the development of stellar physics models, numerical methods, adaptive computational strategies, and an accessible cross-platform simulation environment.

Explodev is freely available, without restrictions on its intended audience.

Explodev 是由恒星物理爱好者以个人项目形式独立开发的一维恒星结构与演化计算软件。

软件通过数值求解恒星结构、能量输运、核燃烧及化学演化方程，计算恒星内部结构及其随时间的演化，而非依赖预先计算的演化轨迹进行插值或经验拟合。

本项目主要关注恒星物理模型、数值计算方法、自适应计算策略以及便捷的跨平台模拟环境的开发。

Explodev 免费发行，不限定使用对象。

Physical Framework | 物理框架

Explodev incorporates physical models and numerical prescriptions for:

* Stellar structure and energy transport.
* Equations of state.
* Radiative and conductive opacities.
* Nuclear reaction networks and energy generation.
* Neutrino energy losses.
* Convection and chemical mixing.
* Convective overshooting and semiconvection.
* Rotational evolution and associated mixing.
* Stellar winds and mass loss.
* Hydrostatic and semi-implicit hydrodynamic evolution.

Explodev 包含以下物理模型与计算处方：

* 恒星结构与能量输运。
* 物质状态方程。
* 辐射不透明度与热传导不透明度。
* 核反应网络与核能产生。
* 中微子能量损失。
* 对流与化学混合。
* 对流过冲与半对流。
* 恒星自转演化及相关混合过程。
* 恒星风与质量损失。
* 静水力学与半隐式流体动力学演化。

Numerical Framework | 数值计算框架

The numerical framework of Explodev is designed to accommodate the substantial variations in spatial and temporal scales encountered throughout stellar evolution.

Its numerical capabilities include:

* Implicit nonlinear equation solving.
* Adaptive spatial mesh refinement and redistribution.
* Adaptive timestep control.
* Coupled stellar structure and chemical evolution calculations.
* Numerical treatment of convective boundaries and composition gradients.
* Adaptive convergence and failure recovery strategies.
* Numerical treatment of thermonuclear instabilities and shell flashes.
* Model preservation, restoration, and continuation.

Selected numerical methods and physical implementations draw upon published stellar evolution literature and established stellar evolution codes, including MESA.

Explodev 的数值计算框架旨在处理恒星演化过程中空间尺度与时间尺度的显著变化。

其数值计算功能包括：

* 隐式非线性方程组求解。
* 自适应空间网格细化与重新分布。
* 自适应时间步长控制。
* 恒星结构与化学演化耦合计算。
* 对流边界及化学组成梯度的数值处理。
* 自适应收敛控制与求解失败恢复策略。
* 热核不稳定性与壳层闪燃的数值处理。
* 恒星模型保存、恢复与续算。

部分数值方法及物理实现参考了已发表的恒星演化文献与包括 MESA 在内的既有恒星演化程序。

Evolutionary Capabilities | 演化计算能力

Explodev supports simulations across a broad range of stellar masses, chemical compositions, and evolutionary conditions.

Evolutionary stages and physical phenomena addressed by the project include:

* Pre-main-sequence evolution.
* Main-sequence evolution.
* Hertzsprung-gap evolution.
* Red giant and red supergiant evolution.
* First and second dredge-up.
* Core helium burning.
* Blue loops.
* Core helium flashes and subsequent subflashes.
* Hydrogen and helium shell flashes.
* Asymptotic giant branch evolution.
* Thermal pulses and hot-bottom burning.
* Super-asymptotic giant branch evolution.
* Advanced nuclear burning.
* White dwarf formation and cooling.

The accessible evolutionary stages depend on the initial stellar parameters, physical prescriptions, numerical settings, and the current implementation.

Explodev 支持不同恒星质量、化学组成及演化条件下的数值模拟。

本项目涉及的恒星演化阶段与物理现象包括：

* 前主序演化。
* 主序演化。
* 赫氏间隙演化。
* 红巨星与红超巨星演化。
* 第一次与第二次上翻。
* 核心氦燃烧。
* 蓝回圈。
* 核心氦闪及后续氦子闪。
* 氢壳闪与氦壳闪。
* 渐近巨星支演化。
* 热脉冲与热底燃烧。
* 超渐近巨星支演化。
* 高级核燃烧。
* 白矮星形成与冷却。

实际可计算的演化阶段取决于恒星初始参数、物理处方、数值设置及当前版本的具体实现。

Visualization and Data Output | 可视化与数据输出

Explodev provides visualization and data output facilities for examining stellar evolution and internal structure.

Available capabilities include:

* Real-time Hertzsprung–Russell diagrams.
* Stellar internal structure visualization.
* Chemical abundance profiles.
* Nuclear energy generation profiles.
* Convective and mixing region visualization.
* Stellar evolutionary history.
* Kippenhahn diagram data.
* Numerical data export.
* Evolutionary animation and video output.

Explodev 提供用于分析恒星演化及内部结构的可视化与数据输出功能，包括：

* 实时赫罗图。
* 恒星内部结构可视化。
* 化学元素丰度剖面。
* 核能产生率剖面。
* 对流区与混合区可视化。
* 恒星演化历史记录。
* Kippenhahn 图数据。
* 数值计算数据导出。
* 恒星演化动画及视频输出。

Platforms | 支持平台

Explodev is developed primarily in C++ with an emphasis on cross-platform compatibility and straightforward deployment.

The project targets the following platforms:

Platform / 平台	Architecture / 架构
Windows	x86-64
Windows	ARM64
Linux	x86-64
Android	ARM64

Platform availability may vary between releases. Please refer to the corresponding release notes for actual binary availability and installation requirements.

Explodev 主要使用 C++ 开发，注重跨平台兼容性与部署的便捷性。

不同发行版本所支持的平台可能有所不同，实际可用的编译产物及安装要求请参阅相应版本的发行说明。

Downloads and Installation | 下载与安装

This repository serves as an official distribution channel for Explodev.

Executable programs, installation packages, physical data packages, documentation, and release notes are distributed through GitHub Releases.

Please refer to the Releases section or the official website for available versions and installation instructions.

本仓库为 Explodev 的官方发行渠道之一。

可执行程序、安装包、物理数据包、使用文档及版本更新说明通过 GitHub Releases 发布。

请前往本仓库的 Releases 页面或官方网站获取可用版本及安装说明。

Physical Data Packages | 物理数据包

Explodev uses dedicated physical data packages containing the physical tables and numerical data required for stellar evolution calculations.

Depending on the distribution format, these packages may be included with the software or provided as separate downloads.

Users should ensure that the physical data package is compatible with the installed version of Explodev.

Explodev 使用专用物理数据包，其中包含恒星演化计算所需的物理表格及相关数值数据。

根据不同的发行形式，物理数据包可能内置于软件安装包中，也可能作为独立文件提供下载。

使用者应确保物理数据包与所安装的 Explodev 版本兼容。

Development Status | 开发状态

Explodev is currently in the Beta development stage.

The project has demonstrated numerical capabilities across a variety of stellar evolutionary stages. Development continues in the areas of physical consistency, numerical stability, computational efficiency, and robustness under extreme evolutionary conditions.

Certain combinations of stellar parameters and evolutionary conditions may still encounter numerical difficulties or incomplete evolutionary sequences.

The existence of a computational capability does not necessarily imply comprehensive scientific validation across the entire parameter space.

Explodev 目前处于 Beta 开发阶段。

本项目已在多种恒星演化阶段展现出相应的数值计算能力，目前仍在持续完善物理一致性、数值稳定性、计算效率及极端演化条件下的求解稳健性。

部分恒星参数组合及演化条件仍可能出现数值困难或演化序列不完整的情况。

具备某项数值计算能力并不意味着该能力已经在全部参数空间内得到完整的科学验证。

Documentation and Validation | 技术文档与验证

Technical documentation is currently being prepared to describe the physical assumptions, numerical algorithms, computational framework, and evolutionary capabilities of Explodev.

The documentation will include representative evolutionary sequences, internal stellar structures, numerical validation experiments, comparisons with published stellar models, and discussions of known limitations.

Explodev 的技术文档正在编写中，旨在系统说明软件的物理假设、数值算法、计算框架及恒星演化计算能力。

相关文档将包含具有代表性的恒星演化序列、恒星内部结构、数值验证实验、与已发表恒星模型的比较，以及对已知局限性的讨论。

Scientific Responsibility | 科学责任

Explodev is an independently developed stellar evolution project and is not affiliated with the MESA project or any academic institution.

Users should independently assess the physical applicability, numerical convergence, and reliability of computational results before incorporating them into scientific publications or other research.

Feedback, independent validation, and constructive technical discussion are welcome.

Explodev 是独立开发的恒星演化项目，不隶属于 MESA 项目或任何学术机构。

使用者在将计算结果用于学术发表或其他研究之前，应独立评估其物理适用性、数值收敛性及结果可靠性。

欢迎使用者提供反馈、开展独立验证及进行建设性的技术讨论。

Source Code and Licensing | 源代码与许可

Explodev is currently distributed free of charge.

The complete source code of the project is not presently available to the public. This repository primarily serves as a platform for software distribution, documentation, release announcements, and user feedback.

Third-party software components, numerical implementations, and physical data remain subject to their respective licenses and terms of use.

Explodev 目前免费发行。

本项目的完整源代码暂未公开。本仓库主要用于软件分发、技术文档发布、版本公告及使用者反馈。

第三方软件组件、数值实现及物理数据仍遵循其各自的许可证与使用条款。

Contact | 联系方式

Gaouin gazar

天柱大將軍雅王院司

Email: me3simgcl@outlook.com

Official Website | 官方网站

https://gaowin-gazar.space

⸻

Copyright © 2026 Gaouin gazar.

All rights reserved with respect to original project components.