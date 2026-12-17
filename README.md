# 樋口 颯人（Higuchi Hayato）

**量子アルゴリズム研究者 / Quantum Algorithm Researcher — 株式会社QunaSys**

`Quantum algorithms for PDEs` `QSVT` `Koopman–von Neumann / Carleman linearization` `Quantum CFD` `Space plasma simulation`

[Publications](#publications) · [Collaborative Research](#collaborative-research) · [Software](#software--code) · [Experience](#research-experience) · [Presentations](#presentations)

***

株式会社QunaSys Quantum Innovation 部のシニアリサーチャーとして、誤り耐性量子コンピュータ（FTQC）での実行を見据えた、流体・プラズマシミュレーションのための量子アルゴリズムを研究しています。非線形な支配方程式を量子計算で扱うための線形化手法（Koopman–von Neumann 線形化、Carleman 線形化）、量子特異値変換（QSVT）に基づくハミルトニアンシミュレーション、格子ボルツマン法の量子回路実装などが主なテーマです。

2025年3月に九州大学大学院 理学府 地球惑星科学専攻（宇宙地球電磁気学研究室）で博士（理学）を取得しました。在学中はオーロラ電子加速の流体シミュレーション研究から出発し、6次元 Boltzmann（Vlasov）–Maxwell 方程式を解く量子アルゴリズムを開発しました。アルゴリズムの設計と計算量の評価から、Qiskit・Qulacs を用いた量子回路エミュレーションによる数値検証、コードの公開までを一貫して行っています。

趣味は競技かるた（A級5段）と筋トレです。

> **English** — Quantum algorithm researcher at QunaSys Inc. (Tokyo), developing quantum algorithms for fluid and plasma simulation on fault-tolerant quantum computers: Koopman–von Neumann and Carleman linearization of nonlinear PDEs, QSVT-based Hamiltonian simulation, and quantum circuits for the lattice Boltzmann method. I received my Ph.D. in Science from Kyushu University in 2025, where I developed quantum algorithms for the 6D Vlasov (Boltzmann)–Maxwell equations of collisionless space plasmas.

## Research Interests
- 非線形偏微分方程式のための量子アルゴリズム（Koopman–von Neumann 線形化、Carleman 線形化）
- QSVT に基づくハミルトニアンシミュレーションと量子線形微分方程式ソルバー
- 量子計算による流体シミュレーション（格子ボルツマン法、電磁流体力学）と量子 CAE
- 宇宙プラズマの運動論シミュレーション（Vlasov–Maxwell 方程式）の量子計算
- 量子回路エミュレータ（Qiskit Aer GPU、Qulacs）による数値検証と計算量評価

## Publications
引用情報（BibTeX）は [`publications.bib`](./publications.bib) にまとめています。

### 主著論文・国際会議論文（First-author）
† equal contribution

1. **H. Higuchi**†, Y. Ito†, K. Sakamoto, K. Fujii, A. Yoshikawa, "A Quantum Algorithm for Nonlinear Electromagnetic Fluid Dynamics via Koopman-von Neumann Linearization," *arXiv:2509.22503* (2025). [[arXiv]](https://arxiv.org/abs/2509.22503) [[Code]](https://github.com/Hayato-Higuchi/KvN-QSVT-Qulacs)
   - 概要：宇宙プラズマの非線形電磁流体力学を Koopman–von Neumann 線形化で Schrödinger 方程式に写像し、QSVT によるハミルトニアンシミュレーションで時間発展させる量子アルゴリズム。時間計算量 $O(sN_x\,\mathrm{polylog}(N_x)\,T)$ を示し、空間計算量を $O(sN_x^s)$ から $O(s\,\mathrm{polylog}(N_x))$ へ指数的に削減。Qulacs 上で Kelvin–Helmholtz 不安定性を含む 1D/2D の数値検証を実施。
2. **H. Higuchi**, J. W. Pedersen, K. Toyoizumi, K. Yoshikawa, C. Kiumi, A. Yoshikawa, "Quantum calculation for two-stream instability and advection test of Vlasov–Maxwell equations: numerical evaluation of Hamiltonian simulation," *Journal of Plasma Physics* **91**(4), E116 (2025). [[DOI]](https://doi.org/10.1017/S0022377825100500) [[arXiv]](https://arxiv.org/abs/2408.11550) (Open Access)
   <details>
   <summary>Abstract</summary>

   The Vlasov-Maxwell equations provide kinetic simulations of collisionless plasmas, but numerically solving them on classical computers is often impractical. This is due to the computational resource constraints imposed by the time evolution in the 6-dimensional phase space, which requires broad spatial and temporal scales. In this study, we develop a quantum-classical hybrid Vlasov-Maxwell solver. Specifically, the Vlasov solver implements the Hamiltonian simulation based on Quantum Singular Value Transformation (QSVT), coupled with a classical Maxwell solver. We perform numerical simulation of a 1D advection test and a 1D1V two-stream instability test on the Qiskit-Aer-GPU quantum circuit emulator with an A100 GPU. The computational complexity of our quantum algorithm can potentially be reduced from the classical $O(N^6T^2)$ to $O(\mathrm{poly}(\log(N),N,T))$ for the N grid system and simulation time T. Furthermore, the numerical analysis reveals that our quantum algorithm is robust under larger time steps compared with classical algorithms with the constraint of Courant-Friedrichs-Lewy (CFL) condition.

   </details>
3. **H. Higuchi**, Y. Ito, K. Sakamoto, K. Fujii, J. W. Pedersen, A. Yoshikawa, "A Quantum Algorithm for Nonlinear Electromagnetic Fluid Dynamics via Koopman-von Neumann Linearization: 1D Numerical Evaluation Using Qulacs," in *Proc. 2025 IEEE International Conference on Quantum Software (QSW)*, pp. 35–40 (2025). [[DOI]](https://doi.org/10.1109/QSW67625.2025.00014)
4. **H. Higuchi**, J. W. Pedersen, A. Yoshikawa, "Quantum numerical computation of the classical kinetic equation by quantum computer: new method for the Boltzmann equation in 6D collisionless plasma," in *Proc. XXXVth URSI General Assembly and Scientific Symposium (URSI GASS 2023)*, Sapporo, Japan (2023). [[PDF]](https://www.ursi.org/proceedings/procGA23/papers/2572.pdf)
5. **H. Higuchi**, J. W. Pedersen, A. Yoshikawa, "Quantum Calculation of Classical Kinetic Equations: A Novel Approach for Numerical Analysis of 6D Boltzmann-Maxwell Equations in Collisionless Plasmas Using Quantum Computing," *arXiv:2306.05967* (2023). [[arXiv]](https://arxiv.org/abs/2306.05967) [[Code]](./Higuchi%20et%20al2023%20code/)
   <details>
   <summary>Abstract</summary>

   A novel quantum algorithm for solving the Boltzmann-Maxwell equations of the 6D collisionless plasma is proposed. The equation describes the kinetic behavior of plasma particles in electromagnetic fields and is known for the classical first-principles equations in various domains, from space to laboratory plasmas. We have constructed a quantum algorithm for a future large-scale quantum computer to accelerate its costly computation. This algorithm consists mainly of two routines: the Boltzmann solver and the Maxwell solver. Quantum algorithms undertake these dual procedures, while classical algorithms facilitate their interplay. Each solver has a similar structure consisting of three steps: Encoding, Propagation, and Integration. We conducted a preliminary implementation of the quantum algorithm and performed a parallel validation against a comparable classical approach. IBM Qiskit was used to implement all quantum circuits.

   </details>

### 共同研究・共著論文（Co-authored）
1. K. Kanno, K. Ueno, **H. Higuchi**, M. Okamoto, Y. Yoshizuru, R. Ishimaru, T. Takagi, K. Sakamoto, "Explicit Quantum Circuit Simulation of Nonlinear 1-Dimensional Fluid with Carleman-linearized Boltzmann Method," *arXiv:2606.12770* (2026). [[arXiv]](https://arxiv.org/abs/2606.12770)
   - 概要：QunaSys と東京ガス株式会社の共同研究。1次元格子ボルツマン模型に 2 次の Carleman 線形化で主要な非線形項を取り込み、基本ゲートレベルの明示的な量子回路を構成。QSVT を用いたテイラー展開型 ODE ソルバーで終状態を準備し、ゲート数・量子ビット数が格子点数に対して対数スケールすることを示した。
2. M. Zhu, **H. Higuchi**, H. Iwakiri, K. Nakamura, N. Sueishi, S.-Y. Tseng, S. Tsutsui, "Fixing Divergence in Carleman Linearization via Analytical Continuation," *arXiv:2607.05873* (2026). [[arXiv]](https://arxiv.org/abs/2607.05873)
   - 概要：Carleman 線形化の打ち切り解が一定時間後に指数発散する原因を、級数の収束半径外での評価にあると特定し、解析接続に基づく正則化関数の導入で発散を解消。logistic・KPP–Fisher・phase-field 方程式で検証し、logistic 方程式では LCU による量子回路実装と計算量・誤差解析を行った。

### 学位論文（Thesis）
- 樋口颯人, "Quantum Computing for Space Plasmas: Applications to Vlasov-Maxwell Systems through Hamiltonian Simulation," 博士論文, 九州大学大学院 理学府 地球惑星科学専攻, 2025年3月.
- 樋口颯人, 「電離圏分極型PBIに伴う電子加速機構を再現する3次元電子流体加速シミュレータの開発」(Development of three-dimensional electrohydrodynamic acceleration simulators to reproduce the electron acceleration mechanism associated with ionospheric polarization PBI), 修士論文, 九州大学大学院 理学府 地球惑星科学専攻, 2022年2月. [[PDF]](./%E4%BF%AE%E5%A3%AB%E8%AB%96%E6%96%872022_%E6%A8%8B%E5%8F%A3%E9%A2%AF%E4%BA%BA.pdf)

## Collaborative Research
所属機関・研究室の枠を越えて進めている（進めてきた）共同研究です。

| テーマ | 共同研究者・機関 | 主な成果 |
|---|---|---|
| 音響解析に向けた固有モード取得の量子アルゴリズム（量子 CAE） | 豊田中央研究所（佐藤勇気）, トヨタシステムズ（丹後秀一）, QunaSys（菅野恵太, 筒井翔一郎） | 日本機械学会 第39回計算力学講演会（CMD2026）, 第3回 Quantum CAE研究会（2026） |
| Carleman 線形化格子ボルツマン法による非線形流体の量子回路シミュレーション | 東京ガス株式会社, QunaSys（菅野恵太, 上野和雅 ほか） | [arXiv:2606.12770](https://arxiv.org/abs/2606.12770), 第19回量子ソフトウェア研究発表会（2026, 予定） |
| 格子ボルツマン法に基づく流体シミュレーションの量子回路実装 | QunaSys（上野和雅, 李泰憲, 菅野恵太） | 第16回量子ソフトウェア研究発表会（2025）, 第39回数値流体力学シンポジウム（2025） |
| Carleman 線形化の発散問題と解析接続による正則化 | QunaSys（M. Zhu, S. Tsutsui, H. Iwakiri ほか） | [arXiv:2607.05873](https://arxiv.org/abs/2607.05873), APS Global Physics Summit 2026, 第16回量子ソフトウェア研究発表会（2025） |
| Koopman–von Neumann 線形化と QSVT による非線形電磁流体の量子アルゴリズム | 大阪大学 藤井啓祐研究室（伊藤優輝, 坂本一樹, 藤井啓祐）, 九州大学（吉川顕正） | [arXiv:2509.22503](https://arxiv.org/abs/2509.22503), [IEEE QSW 2025](https://doi.org/10.1109/QSW67625.2025.00014), [KvN-QSVT-Qulacs](https://github.com/Hayato-Higuchi/KvN-QSVT-Qulacs) |
| QSVT ハミルトニアンシミュレーションによる Vlasov–Maxwell 方程式の量子–古典ハイブリッドソルバー | J. W. Pedersen（理化学研究所）, 豊泉喜一郎（慶應義塾大学）, 吉川耕司（筑波大学）, 黄海仲星（大阪大学）, 吉川顕正（九州大学） | [J. Plasma Phys. 91, E116 (2025)](https://doi.org/10.1017/S0022377825100500), CCP2024, AGU Fall Meeting 2024 |
| 磁気圏–電離圏結合系（IAR・Alfvén 波）の非線形 MHD・多流体シミュレーション | 川上航典, 吉川顕正（九州大学）, 深沢圭一郎（総合地球環境学研究所） | AGU Fall Meeting 2024–2025, GEM Workshop 2024–2025, JpGU 2024–2026, SGEPSS 2024–2026 などでの共著発表 |
| 2流体プラズマモデルへのテンソルネットワーク法の応用 | 溝上雄大, 吉川顕正（九州大学） | 第156回地球電磁気・地球惑星圏学会での共著発表（2024） |

## Software / Code
| Repository | 内容 | 関連論文 |
|---|---|---|
| [KvN-QSVT-Qulacs](https://github.com/Hayato-Higuchi/KvN-QSVT-Qulacs) | Koopman–von Neumann 線形化と QSVT による非線形電磁流体シミュレーションの実装。1D（プラズマ振動・移流テスト）と 2D（Kelvin–Helmholtz 不安定性を含む）の数値実験、MPI 並列化、論文図の再現スクリプトを収録（Python / Qulacs, MIT License） | [arXiv:2509.22503](https://arxiv.org/abs/2509.22503) |
| [Higuchi et al2023 code](./Higuchi%20et%20al2023%20code/) | 6次元無衝突 Boltzmann–Maxwell 方程式の量子計算アルゴリズムのうち、Boltzmann ソルバーの量子回路（Encoding → Propagation → Integration）を構築するコード（Python / Qiskit） | [arXiv:2306.05967](https://arxiv.org/abs/2306.05967) |

## Research Experience
### Position: Senior Researcher, QunaSys Inc.
### *2025.4 ~*
**流体・プラズマシミュレーションのための誤り耐性量子コンピュータ向け量子アルゴリズムの研究開発**
> - *株式会社QunaSys Quantum Innovation 部*
> - Koopman–von Neumann 線形化と QSVT による非線形電磁流体の量子アルゴリズム（大阪大学・九州大学との共同研究）：[arXiv:2509.22503](https://arxiv.org/abs/2509.22503), [公開コード](https://github.com/Hayato-Higuchi/KvN-QSVT-Qulacs)
> - Carleman 線形化格子ボルツマン法による非線形流体の量子回路シミュレーション（東京ガス株式会社との共同研究）：[arXiv:2606.12770](https://arxiv.org/abs/2606.12770)
> - 解析接続による Carleman 線形化の発散の解消：[arXiv:2607.05873](https://arxiv.org/abs/2607.05873)
> - 量子 CAE：音響解析に向けた固有モード取得の量子アルゴリズム（豊田中央研究所・トヨタシステムズとの共同研究）

### *2026.11 ~*
**産業技術総合研究所（産総研）G-QuAT 量子アプリケーションチームに出向**
> - 株式会社QunaSysから、産総研 量子・AI融合技術ビジネス開発グローバル研究センター（G-QuAT）の[量子アプリケーションチーム](https://unit.aist.go.jp/g-quat/ja/groups/qat.html)に出向。

### Position: Graduate student (M.Sc. / Ph.D.), Space-Earth Electromagnetism Laboratory, Kyushu University
### *2024.10 ~ 12*
**カリフォルニア大学バークレー校宇宙科学研究所にて太陽プラズマシミュレーションの研究滞在**
> - 太陽探査プロジェクトのX線観測手法やPICシミュレーション研究の調査、ディスカッション
> - 太陽探査の量子コンピューティング応用を議論

### *2024.4 ~ 7*
**オーストリア科学アカデミー宇宙研究所にて運動論的プラズマシミュレーション・惑星探査の研究滞在**
> - 深宇宙探査プロジェクトの観測データやシミュレーション研究の調査、ディスカッション
> - 宇宙機その場観測のreconstruction問題の量子コンピューティング応用を議論

### *2023.5 ~*
**深宇宙探査の観測データ圧縮問題を解決する量子センシングとシミュレーションデータ同化構想**
> - *博士課程研究*
> - 量子回路シミュレータQiskitを使って量子データ変換量子アルゴリズムを構築・検証
> - 深宇宙探査機の高解像度観測データをシミュレーションインプットにマッピング、平滑化

### *2021.6 ~*
**量子誤り耐性量子コンピュータを用いた太陽-地球間の大規模宇宙プラズマ環境予測シミュレータの開発**
> - *博士課程研究*
> - 量子回路シミュレータQiskitを使って量子アルゴリズムを構築・検証
> - 世界初、太陽系の非線形宇宙プラズマシミュレータ(Boltzmann-Maxwell方程式)の量子計算アプリケーションを開発
> - QSVT に基づくハミルトニアンシミュレーションによる量子–古典ハイブリッド Vlasov–Maxwell ソルバーを開発し、Qiskit-Aer-GPU 上で数値検証
> - 成果：[J. Plasma Phys. 91, E116 (2025)](https://doi.org/10.1017/S0022377825100500), [arXiv:2306.05967](https://arxiv.org/abs/2306.05967), [URSI GASS 2023](https://www.ursi.org/proceedings/procGA23/papers/2572.pdf), [公開コード](./Higuchi%20et%20al2023%20code/)

### *2020.4 - 2022.3*
**Poleward Boundary Intensificationを再現するためのオーロラ電子加速シミュレーション開発**
> - *修士課程研究*
> - Juliaを用いた電磁プラズマ流体方程式と衝突性Hall MHDのハイブリッド数値計算モデル開発
> - オーロラ粒子として十分な粒子加速を得た
> - 修士論文：[電離圏分極型PBIに伴う電子加速機構を再現する3次元電子流体加速シミュレータの開発 (PDF)](./%E4%BF%AE%E5%A3%AB%E8%AB%96%E6%96%872022_%E6%A8%8B%E5%8F%A3%E9%A2%AF%E4%BA%BA.pdf)

### *2019.10 ~*
**MAGnetic Data Acquisition System(MAGDAS)プロジェクトのサポート**
> - *研究室プロジェクト*
> - 全球的地磁気地上磁場観測ネットワーク[MAGDAS](http://magdas2.serc.kyushu-u.ac.jp) の磁力計を設置、運用、保守、点検のサポート
> - 観測データのMatlab解析

## Education
### *2013.4 - 2016.3*
> 福岡県立筑紫丘高等学校　理数科
### *2016.4 - 2020.3*
> 九州大学　理学部　物理学科
### *2020.4 - 2022.3*
> 九州大学大学院　理学府　地球惑星科学専攻　修士課程
### *2022.4 - 2025.3*
> 九州大学大学院　理学府　地球惑星科学専攻　博士課程（博士（理学）取得）
### *2025.4 - 現在*
> 株式会社QunaSys

## Awards and Honors
> - 2012年度先端科学技術体験合宿科学講座３優秀賞受賞
> - 2015年度九州大学理学部主催エクセレントスチューデントインサイエンス(物理学)にて最優秀賞受賞
> - 2019年度全国大学かるた大会団体戦において89校中全国4位を獲得(九州大学代表メンバー主将)
> - 2023年度量子ネイティブシンポジウムにて学生優秀発表賞受賞

### Invited Talks
> - (Invited) Higuchi, H, J. W. Pedersen and A. Yoshikawa, Quantum Calculation for Kinetic Multi-scale Auroral Mechanism: A Novel Approach to Numerical Analysis from Kinetic Alfvén Wave Scales to MHD Scales, American Geophysical Union Fall Meeting 2023, 2023.12.11, Oral
> - (Invited) Higuchi, H, J. W. Pedersen, K. Toyoizumi, K. Yoshikawa, C. Kiumi, A. Yoshikawa, Quantum Computing for Space Plasma Simulations, 1st International Workshop on Quantum Cryogenic and Superconductive Computing (QUEST2024), 2024.9.10, Oral
> - (Invited) 樋口颯人, 伊藤優輝, 坂本一樹, 藤井啓祐, 吉川顕正, Koopman-von Neumann線形化した非線形電磁流体力学の量子アルゴリズム, 第２回Quantum CAE研究会, 2025.5.8, 口頭
> - (Invited) Higuchi, H, Y. Ito, K. Sakamoto, K. Fujii, J. W. Pedersen, A. Yoshikawa, A Quantum Algorithm for Nonlinear Electromagnetic Fluid Dynamics via Koopman-von Neumann Linearization: 2D Numerical Validation with Qulacs, 51st European Physical Society Conference on Plasma Physics, Quantum Computing for Plasma Physics Satellite Meeting, 2025.7.12, Oral
> - (Invited) 樋口颯人, 量子コンピューティングの現状と流体・プラズマシミュレーションへの応用可能性, ムーンショット型研究開発事業 目標10 小澤プロジェクト 課題1-4 第4回課題検討会, 2026.10.21, 口頭

## Grants and Fellowships
> - 2021年度九州大学院研究支援奨学金に採択
> - 2022年度九州大学先導的人材育成フェローシップ事業研究奨励金(量子分野)に採択
> - 2023年度未踏ターゲット事業(量子コンピュータを活用したソフトウェア開発分野)の書類選考通過、最終選考のヒアリング審査進出
> - 2023年度SGEPSS国際学術交流事業 国際学術交流若手派遣 採択

## Skills
- **Programming Languages:** `Python` `Julia` `Matlab` `C` `FORTRAN` `HTML`
- **Quantum / Scientific Computing:** `Qiskit` `Qiskit Aer (GPU)` `Qulacs` `NumPy` `SciPy` `mpi4py`
- **Environments:** `Visual Studio Code` `Emacs`
- **Qualifications:** `博士（理学）取得` `普通自動車第一種運転免許`
- **Other:** `競技かるたA級5段` `美味しいお店探し`

## Presentations

本人の登壇に加え、共著発表も掲載しています。主催者資料等で役割を確認できたものは、本人登壇と共著を区別しています。今後の登壇予定は末尾に分けています。
### 国際学会・シンポジウム等における発表
> - Higuchi, H, and A. Yoshikawa, Electron acceleration mechanism in "ionospheric polarized Poleward Boundary Intensification": A new validation with 3-dimensional fluid electron acceleration simulators, American Geophysical Union Fall Meeting 2021, 2021.12.13, Poster
> - Higuchi, H, J. W. Pedersen and A. Yoshikawa, Quantum numerical computation of the classical kinetic equation by quantum computer: new method for the Boltzmann equation in 6D collisionless plasma, the 35th URSI General Assembly and Scientific Symposium 2023 SAPPORO, 2023.8.25, Oral
> - Higuchi, H, J. W. Pedersen and A. Yoshikawa, A Novel Application of Nonlinear PDEs Quantum Algorithms: Toward Large-Scale Space Plasma Simulations, 10th International Workshop of Quantum Simulation and Quantum Walks, 2023.11.10, Poster
> - (Invited) Higuchi, H, J. W. Pedersen and A. Yoshikawa, Quantum Calculation for Kinetic Multi-scale Auroral Mechanism: A Novel Approach to Numerical Analysis from Kinetic Alfvén Wave Scales to MHD Scales, American Geophysical Union Fall Meeting 2023, 2023.12.11, Oral
> - Higuchi, H, J. W. Pedersen and A. Yoshikawa, Quantum Computing for Future Super Large-Scale Plasma Simulations: A Novel Approach for Simulating the Vlasov-Maxwell System, European Geosciences Union General Assembly 2024, 2024.4.15, Oral
> - Kawakami, K., A. Yoshikawa, K. Fukazawa, H. Higuchi, An Investigation of Perpendicular Ponderomotive Force in Standing Alfven Wave Structures within the Ionospheric Alfven Resonator to Elucidate the Formation Process of Auroral Acceleration Regions, GEM Summer Workshop 2024, 2024.6.27, Poster
> - Higuchi, H, J. W. Pedersen, K. Toyoizumi, K. Yoshikawa, C. Kiumi, A. Yoshikawa, Development of a Quantum-Classical Hybrid Solver for Nonlinear Vlasov-Maxwell Equations for Space Plasma Simulations, Conference on Computational Physics (CCP2024), 2024.7.8, Oral
> - (Invited) Higuchi, H, J. W. Pedersen, K. Toyoizumi, K. Yoshikawa, C. Kiumi, A. Yoshikawa, Quantum Computing for Space Plasma Simulations, 1st International Workshop on Quantum Cryogenic and Superconductive Computing (QUEST2024), 2024.9.10, Oral
> - Higuchi, H, J. W. Pedersen, K. Toyoizumi, K. Yoshikawa, C. Kiumi, A. Yoshikawa, Quantum-Classical Hybrid Numerical Simulation for Solving the Vlasov-Maxwell Equations: Numerical Evaluation of Hamiltonian Simulations, American Geophysical Union Fall Meeting 2024, 2024.12.11, Poster
> - Kawakami, K., A. Yoshikawa, K. Fukazawa, H. Higuchi, The IAR cavity development investigation including perpendicular ponderomotive force using 2-dimensional ideal MHD simulation, American Geophysical Union Fall Meeting 2024, 2024.12.12, Poster
> - Kawakami, K., A. Yoshikawa, K. Fukazawa, H. Higuchi, The Role of Nonlinear Ampere Force for IAR Density Structure Evolution, 2025 Joint CEDAR-GEM Workshop, 2025.6.22-27, Poster
> - Higuchi, H, Y. Ito, K. Sakamoto, K. Fujii, J. W. Pedersen, A. Yoshikawa, A Quantum Algorithm for Nonlinear Electromagnetic Fluid Dynamics via Koopman-von Neumann Linearization: 1D Numerical Evaluation using Qulacs, IEEE International Conference on Quantum Software (QSW 2025), 2025.7.7, Oral
> - (Invited) Higuchi, H, Y. Ito, K. Sakamoto, K. Fujii, J. W. Pedersen, A. Yoshikawa, A Quantum Algorithm for Nonlinear Electromagnetic Fluid Dynamics via Koopman-von Neumann Linearization: 2D Numerical Validation with Qulacs, 51st European Physical Society Conference on Plasma Physics, Quantum Computing for Plasma Physics Satellite Meeting, 2025.7.12, Oral
> - Kawakami, K., A. Yoshikawa, K. Fukazawa, H. Higuchi, Modeling of the Nonlinear Evolution of Ionospheric Alfven Resonator Using Multi-Fluid MHD Simulation, American Geophysical Union Fall Meeting 2025, 2025.12.15-19, Oral
> - Yuki Ito, Hayato Higuchi, Kazuki Sakamoto, Keisuke Fujii, Akimasa Yoshikawa, A Quantum Algorithm for Nonlinear Electromagnetic Fluid Dynamics via Koopman-von Neumann Linearization, QIP 2026 (Riga), 2026.1.27, Poster (co-author) — [Program, Poster Session 2 #44](https://qip2026.lu.lv/programme/poster-sessions/)
> - Zhu, M, H. Higuchi, S. Tsutsui, H. Iwakiri, S.-Y. Tseng, N. Sueishi, Fixing Divergence in Carleman Linearization via Analytical Continuation, APS Global Physics Summit 2026 (Virtual), 2026.3.18, Oral
> - Higuchi, H, Y. Ito, K. Sakamoto, K. Fujii, A. Yoshikawa, A Quantum Algorithm for Nonlinear Electromagnetic Fluid Dynamics via Koopman-von Neumann Linearization, APS Global Physics Summit 2026, 2026.3.19, Poster
> - Yuki Ito, Hayato Higuchi, Kazuki Sakamoto, Keisuke Fujii, Akimasa Yoshikawa, A Quantum Algorithm for Nonlinear Electromagnetic Fluid Dynamics via Koopman-von Neumann Linearization, Quantum Innovation 2026 (Nagoya), 2026.12.8–11 (conference dates), Poster (co-author) — [Presentation record](https://sites.google.com/view/yuki-itoh-website/%E3%83%9B%E3%83%BC%E3%83%A0)

### 国内学会・シンポジウム等における発表
> - 樋口颯人, 電離層分極型PBIにおける3次元運動論的電子加速シミュレーションと新加速モデルの構築に向けて, 宇宙地球惑星科学若手会夏の学校2020, 2020.9.3, 口頭
> - Higuchi, H. and A. Yoshikawa, Exploring the Electron Acceleration Mechanism in the Poleward Boundary Intensification, 日本地球惑星科学連合2021年大会, 2021.6.6, 英語口頭
> - 樋口颯人, Electron acceleration mechanism in ionospheric polarized PBI: A new solution developed from 3D fluid electron acceleration simulators, 宇宙地球惑星科学若手会夏の学校2021, 2021.9.9, 口頭
> - 樋口颯人, 吉川顕正, Poleward Boundary Intensificationにおける電子加速メカニズムを再現する3次元流体シミュレータの開発, 「STE現象報告会」「MTI研究集会」「宇宙空間からの地球超高層大気観測に関する研究会」「太陽地球系物理学分野のデータ解析手法、ツールの理解と応用研究集会」合同研究集会, 2021.9.30, 口頭
> - 樋口颯人, 吉川顕正, 電離圏分極型PBIにおける電子加速メカニズム：3次元流体的電子加速シミュレータから得られる新機構, 第150回地球電磁気・地球惑星圏学会総会・講演会, 2021.11.3, 口頭
> - Higuchi, H. and A. Yoshikawa, Physics of Magnetosphere-Ionosphere Coupling System from the Collisional Three-Fluid Model, 日本地球惑星科学連合2022年大会, 2022.5.25, ポスター
> - 樋口颯人, 吉川顕正, Quantum Algorithm for Clarifying Auroral Acceleration Mechanism by Collisional Boltzmann-Maxwell Equation, 宇宙地球惑星科学若手会夏の学校2022, 2022.9.8, 口頭
> - 樋口颯人, 吉川顕正, Development of Quantum Algorithm for Clarifying Auroral Electron Acceleration Mechanism by Collisional Boltzmann-Maxwell Equation, 第152回地球電磁気・地球惑星圏学会総会・講演会, 2022.11.5, 口頭
> - 樋口颯人, J. W. Pedersen, 吉川顕正, 量子コンピュータによる古典運動論的方程式の量子数値計算：6次元無衝突プラズマのBoltzmann-Maxwell方程式の新計算手法, STEシミュレーション研究会・KDKシンポジウム合同研究会, 2023.3.8, 口頭
> - Higuchi, H., J. W. Pedersen, A. Yoshikawa, 量子コンピュータによる古典的運動論的方程式の量子数値計算：6次元無衝突プラズマのBoltzmann方程式の新手法, 日本地球惑星科学連合2023年大会, 2023.5.22, 口頭
> - 樋口颯人, J. W. Pedersen, 吉川顕正, Quantum Calculations of Boltzmann-Maxwell's Coupled Systems by Velocity Moments, 宇宙地球惑星科学若手会夏の学校2023, 2023.9.4, 口頭
> - 樋口颯人, J. W. Pedersen, 吉川顕正, Self-Consistent Quantum Calculations of the 6D Boltzmann-Maxwell System in Collisionless Plasmas Using Quantum Computer, 第154回地球電磁気・地球惑星圏学会総会・講演会, 2023.9.25, 口頭
> - 樋口颯人, J. W. Pedersen, 吉川顕正, Quantum Calculation of Classical Kinetic Equations: A Novel Approach for Numerical Analysis of 6D Boltzmann-Maxwell Equations in Collisionless Plasmas Using Quantum Computing, YITP場の理論の新しい計算方法2023 量子計算とテンソルネットワークに関するスクール, 2023.10.13, 口頭
> - 樋口颯人, J. W. Pedersen, 黄海仲星, 吉川耕司, 吉川顕正, 量子特異値変換を使ったVlasov-Maxwell系の量子計算アルゴリズムの再構築, STEシミュレーション研究会・KDKシンポジウム合同研究会, 2023.12.21, 口頭
> - 樋口颯人, J. W. Pedersen, 吉川顕正, 宇宙プラズマシミュレーションのための量子アルゴリズム, 量子ネイティブシンポジウム, 2024.1.16, ポスター
> - Kawakami, K., A. Yoshikawa, K. Fukazawa, H. Higuchi, The Role of IAR and Alfven Waves in Auroral Acceleration Region Formation: Elucidating the Initial Formation Process through 3-Dimensional Collisional Hall MHD Simulation, 日本地球惑星科学連合2024年大会, 2024.5.30, ポスター
> - Higuchi, H, J. W. Pedersen, C. Kiumi, K. Yoshikawa, K. Toyoizumi, A. Yoshikawa, Estimation of Simulation Size with Quantum Advantage in Quantum Computation of the Vlasov-Maxwell Equations vs. a Classical High-Accuracy Computational Method, 日本地球惑星科学連合2024年大会, 2024.5.31, 口頭
> - 川上航典, 吉川顕正, 深沢圭一郎, 樋口颯人, 2次元ideal MHDシミュレーションによるIAR領域における低プラズマ密度領域の再現 ―ポンデロモチーブ力の評価―, シンポジウム「太陽地球環境研究の現状と将来」, 2024.9.5, 口頭
> - 樋口颯人, J. W. Pedersen, 豊泉喜一郎, 吉川耕司, 黄海仲星, 吉川顕正, Quantum Computing for Space Plasma Physics, 宇宙地球惑星科学若手会夏の学校2024, 2024.9.6, 口頭
> - 川上航典, 吉川顕正, 深沢圭一郎, 樋口颯人, IAR cavity領域に関する人工衛星・レーダー観測レビューと2次元ideal MHDシミュレーションの比較, 令和6年度STE（太陽地球環境）現象報告会, 2024.9.18, ポスター
> - 溝上雄大, 樋口颯人, 吉川顕正, 2流体プラズマモデルへのテンソルネットワーク法応用に向けて, 第156回地球電磁気・地球惑星圏学会総会・講演会, 2024.11.25, ポスター
> - 川上航典, 吉川顕正, 深沢圭一郎, 樋口颯人, 2次元ideal MHDシミュレーションによるIAR領域における低プラズマ密度領域の再現 ―ポンデロモチーブ力の評価―, 第156回地球電磁気・地球惑星圏学会総会・講演会, 2024.11.27, 口頭
> - 樋口颯人, J. W. Pedersen, 豊泉喜一郎, 吉川耕司, 黄海仲星, 吉川顕正, 宇宙プラズマシミュレーションの量子コンピューティング：計算複雑性の改善と陽解クーラン条件の大幅な緩和, STEシミュレーション研究会, 2024.12.24, 口頭
> - 樋口颯人, フェロー活動報告（個別演題の公表なし）, 九州大学 令和6年度量子フェローシップ・K2SPRING量子ユニット会議, 2025.2.20, 口頭（本人、プログラム掲載） — [主催者プログラム](https://kyushu-quanta.com/2024/12/27/%E4%BB%A4%E5%92%8C%EF%BC%96%E5%B9%B4%E5%BA%A6%E9%87%8F%E5%AD%90%E3%83%95%E3%82%A7%E3%83%AD%E3%83%BC%E3%82%B7%E3%83%83%E3%83%97%E3%83%BBk2spring%E9%87%8F%E5%AD%90%E3%83%A6%E3%83%8B%E3%83%83%E3%83%88-2/)
> - (Invited) 樋口颯人, 伊藤優輝, 坂本一樹, 藤井啓祐, 吉川顕正, Koopman-von Neumann線形化した非線形電磁流体力学の量子アルゴリズム, 第２回Quantum CAE研究会, 2025.5.8, 口頭
> - 川上航典, 吉川顕正, 深沢圭一郎, 樋口颯人, 2次元多流体プラズマシミュレーションを用いたIAR高度における密度構造の非線形発展, 日本地球惑星科学連合2025年大会, 2025.5.29, 口頭
> - 伊藤優輝, 樋口颯人, 坂本一樹, 藤井啓祐, 吉川顕正, Koopman-von Neumann線形化を用いた非線形プラズマ流体シミュレーションのための量子アルゴリズム, 第15回量子ソフトウェア研究発表会, 2025.6.26, 口頭
> - 樋口颯人, 量子コンピューティングの最前線と企業研究者の働き方, 宇宙地球惑星科学若手会夏の学校2025, 2025.8.28, 口頭
> - 上野和雅, 李泰憲, 樋口颯人, 菅野恵太, 流体シミュレーションのための量子回路実装の実証, 第82回Q-LEAP量子AIセミナー, 2025.9.16, 招待講演（共著。登壇：上野和雅） — [開催報告](https://qleap-qai.jp/seminar/post-3066982.html)・[発表記録](https://kazumasa-ueno.github.io/k_ueno/publications/)
> - 樋口颯人, 伊藤優輝, 坂本一樹, 藤井啓祐, 吉川顕正, Koopman-von Neumann線形化された非線形電磁流体力学系の量子アルゴリズム, 日本機械学会第38回計算力学講演会(CMD2025), 2025.9.25, 口頭
> - Zhu, M, H. Higuchi, S.-Y. Tseng, S. Tsutsui, N. Sueishi, H. Iwakiri, Fixing Divergence in Carleman Linearization via Analytical Continuation, 第16回量子ソフトウェア研究発表会, 2025.10.23, 口頭
> - 上野和雅, 李泰憲, 樋口颯人, 菅野恵太, 格子ボルツマン法に基づく流体シミュレーションのための量子回路実装, 第16回量子ソフトウェア研究発表会, 2025.10.23, 口頭
> - 川上航典, 吉川顕正, 深沢圭一郎, 樋口颯人, 非線形アンペール力による低プラズマ密度領域の形成と位相混合: IAW発展への寄与, 第158回地球電磁気・地球惑星圏学会総会・講演会, 2025.11.26, 口頭
> - 樋口颯人, 伊藤優輝, 坂本一樹, 藤井啓祐, J. W. Pedersen, 吉川顕正, Koopman-von Neumann線形化を用いた非線形電磁流体力学のための量子アルゴリズム, 第158回地球電磁気・地球惑星圏学会総会・講演会, 2025.11.27, 口頭
> - 上野和雅, 李泰憲, 菅野恵太, 樋口颯人, 格子ボルツマン法に基づく流体シミュレーションのための量子回路実装, 第39回数値流体力学シンポジウム, 2025.12.17, 口頭（登壇：樋口颯人） — [JAXA成果報告](https://www.jss.jaxa.jp/ar/j2025/29989/)
> - 樋口颯人, 伊藤優輝, 坂本一樹, 藤井啓祐, 吉川顕正, Koopman-von Neumann線形化された非線形電磁流体力学系の量子アルゴリズム, 第39回数値流体力学シンポジウム, 2025.12.17, 口頭
> - 川上航典, 吉川顕正, 深沢圭一郎, 樋口颯人, dipole座標系における保存形MHDシミュレーションの開発, STEシミュレーション研究会・モデル研究会「太陽地球圏環境予測のためのモデル研究の展望」, 2026.3.9-11, 口頭
> - 樋口颯人, 音響解析のための量子固有モード推定アルゴリズム, 第3回Quantum CAE研究会, 2026.5.7, 口頭
> - Kawakami, K., A. Yoshikawa, K. Fukazawa, H. Higuchi, Development of a 3D Nonlinear MHD Simulation in Dipole Coordinates, 日本地球惑星科学連合2026年大会（JpGU-AGU Joint Meeting 2026）, 2026.5.26, ポスター
> - 伊藤優輝, 樋口颯人, 坂本一樹, 藤井啓祐, 吉川顕正, A Quantum Algorithm for Nonlinear Electromagnetic Fluid Dynamics via Koopman-von Neumann Linearization, 第35回量子情報関西Student Chapter, 2026.7.27, ポスター（共著） — [開催日程](https://sites.google.com/site/qikansai/past/%E7%AC%AC35%E5%9B%9E)・[発表記録](https://sites.google.com/view/yuki-itoh-website/%E3%83%9B%E3%83%BC%E3%83%A0)
> - 樋口颯人, 佐藤勇気, 丹後秀一, 菅野恵太, 筒井翔一郎, 量子コンピュータによる音響解析に向けた固有モード取得の量子アルゴリズム, 日本機械学会第39回計算力学講演会(CMD2026), 2026.9.14, 口頭
> - 川上航典, 吉川顕正, 深沢圭一郎, 樋口颯人, Dipole座標系におけるHLL型解法を用いたideal MHDシミュレーションの開発, STEシミュレーション研究会・モデル研究会 合同研究集会（広島大学）, 2026.9.25, 口頭（共著、プログラム掲載） — [主催者プログラム](https://home.hiroshima-u.ac.jp/miyoshi/ISEEJointWorkshop2026/)
> - 樋口颯人, ピッチ発表, NEDO量子キャラバン in 福岡「量子ば、知っとーと？ - 福岡で出会う、未来の可能性」, 2026.10.8, ピッチ
> - (Invited) 樋口颯人, 量子コンピューティングの現状と流体・プラズマシミュレーションへの応用可能性, ムーンショット型研究開発事業 目標10 小澤プロジェクト 課題1-4 第4回課題検討会, 2026.10.21, 口頭
> - 菅野恵太, 上野和雅, 樋口颯人, 岡本守正, 吉鶴祐耶, 石丸亮哉, 高木永遠, 坂元賢太郎, カールマン線形化ボルツマン法を用いた非線形1次元流体の量子回路シミュレーション, 第19回量子ソフトウェア研究発表会, 2026.11.6, 口頭（共著、プログラム掲載） — [主催者プログラム](https://www.ipsj.or.jp/kenkyukai/event/qs19.html)
> - 川上航典, 吉川顕正, 深沢圭一郎, 樋口颯人, Self-Preconditioning for Inertial Alfvén Wave Development through Shear Alfvén Wave Propagation, 第160回地球電磁気・地球惑星圏学会総会・講演会, 2026.11.9, 口頭（共著、プログラム掲載） — [主催者プログラム](https://secure101.jtbcom.co.jp/sgepss2026/session/html/program/pdf/R006all.pdf#page=14)
> - 川上航典, 吉川顕正, 深沢圭一郎, 樋口颯人, Development of Nonlinear ideal MHD Simulation in Dipole Coordinate with Characteristic Boundary Conditions, 第160回地球電磁気・地球惑星圏学会総会・講演会, 2026.11.10, ポスター（共著、プログラム掲載） — [主催者プログラム](https://sgepss.org/meeting/SGEPSS2026_program.pdf#page=33)
> - 白波瀬利子, 遠藤克浩, 樋口颯人, 木原尚, 久谷雄一, 量子計算に向けた非定常流体解析手法の構築, 日本航空宇宙学会西部支部講演会（2026）, 2026.11.20, 口頭（共著。プログラム上の登壇者：白波瀬利子） — [主催者プログラム（JSASS-2026-S016）](https://branch.jsass.or.jp/west/wp-content/uploads/sites/26/2026/11/80367a17f276a354e8fef19672057ef0.pdf#page=1)

### 今後の講演予定
> - 樋口颯人, Quantum CAE: Research Trends and Hardware Requirements, 九州大学IMI「量子誤り訂正理論の表現論的アプローチと量子人材育成」（2026a034）, 2026.12.18, 口頭（登壇予定、15:00–15:30 JST） — [主催者プログラム](https://joint.imi.kyushu-u.ac.jp/post-20937/)

## Other Experience
<details>
<summary>アウトリーチ・その他の職歴</summary>

### *2013.7 ~*
**星の館(天文台)スタッフ**
> - *ボランティア*
> - 宇宙や星の解説並びに講演担当
> - 天文台の操作、望遠鏡のメンテナンス

### *2017.4 - 2021.2*
**ホテルフロントスタッフ**
> - *アルバイト*
> - 夜間フロント責任者に昇格
> - 接客のノウハウを学んだ

### *2021.1 - 2022.1*
**ECサイト制作**
> - *アルバイト*
> - Shopifyを使ったECサイト構築及び運用
> - ２件の企業サイトを受託

</details>

***
*Last updated: 2026.12*
