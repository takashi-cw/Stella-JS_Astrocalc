# Licensing Notes — 🍎 りんご力学 for Astrocalc

*最終更新: 2026-06-13*

このドキュメントは、Stella-JS-Astrocalc のライセンス適用根拠と、
内包する依存ライブラリ・データのライセンス状況を説明するものです。

法的効力を持つライセンス条文は `LICENSE` ファイルを参照してください。

---

## 本プロジェクトのライセンス

**MIT License** — Copyright (c) 2026 Takashi Shiga

本プロジェクト（Stella-JS-Astrocalc）のソースコード・HTML・JavaScript は MIT ライセンスです。

---

## MIT である根拠

### Swiss Ephemeris との独立性

- Swiss Ephemeris（AGPL）のコードは **一切使用していない・一切触れていない**
- 惑星位置計算は JPL DE440s BSP エフェメリスを直接読み込む独自実装（`src/core/bsp-reader.js`）
- 一次資料（球面三角法の標準定式・天文学文献・著者自身の論文）から **独立実装している**

### 計算の独立実装

すべての占星術・天体計算は以下の標準数式・一次資料に基づき独自に実装しています：

- Meeus "Astronomical Algorithms" — 時刻系変換・GMST・座標変換・ハウス計算
- Ptolemy "Tetrabiblos" — プログレッション・ロットの定義
- Al-Biruni §483–539 — アラビックパーツ 16 種の定義
- Gansten "Primary Directions" — プライマリーディレクションの球面幾何導出
- Lieske et al. 1977 · IAU 2006 · Fairhead-Bretagnon — 歳差・章動・TDB 補正
- 志賀高史「球面幾何と算術から導く占星術計算公式集」(Zenodo, 2026)
  DOI: 10.5281/zenodo.20509281（CC BY-NC-SA 4.0）
  ※ 本論文は本プロジェクトの計算公式の数学的根拠を整理した著者論文です。
     論文の内容（数学的公式・定義）はそれ自体として本プロジェクトに MIT で実装されています。

---

## 内包する依存ライブラリ・データのライセンス

### Stella-JS コアライブラリ（`src/` に内包）

| ファイル | ライセンス | 著作者 |
|---|---|---|
| `src/core/bsp-reader.js` | MIT | Takashi Shiga |
| `src/core/chebyshev.js`  | MIT | Takashi Shiga |
| `src/core/timescale.js`  | MIT | Takashi Shiga |
| `src/core/constants.js`  | MIT | Takashi Shiga |
| `src/astro/coordinates.js` | MIT | Takashi Shiga |
| `src/astro/houses.js`    | MIT | Takashi Shiga |
| `src/astro/precession.js` | MIT | Takashi Shiga |

### JPL DE440s エフェメリス（`data/catalogs/de440s.bsp` に内包）

- **ライセンス：パブリックドメイン**（NASA PDS）
- 出典：Park, R.S., et al., "The JPL Planetary and Lunar Ephemerides DE440 and DE441",
  The Astronomical Journal, 161(3), 105, 2021
- DOI: [10.3847/1538-3881/abd414](https://doi.org/10.3847/1538-3881/abd414)
- NASA の政府著作物として著作権の制約なし。再配布・商用利用ともに制限なし。

### KaTeX（CDN 経由、バンドルなし）

- **ライセンス：MIT**
- 著作者：Khan Academy
- 本プロジェクトでは CDN（`cdn.jsdelivr.net`）経由で参照。ソースには含まれない。

### Nominatim / OpenStreetMap（API 経由、データバンドルなし）

- **ライセンス：ODbL 1.0**（OpenStreetMap Foundation）
- `index.html` の地名検索機能で API を呼び出すのみ。データ自体はバンドルしない。
- 利用規約：[nominatim.org/release-docs/latest/api/Overview/](https://nominatim.org/release-docs/latest/api/Overview/)

---

## 免責事項（MIT に加えて）

- 本プロジェクトが出力する天体位置・ハウスカスプ・アスペクト等の計算結果は
  **情報提供・検証目的** であり、占星術的判断・法的判断の根拠として保証するものではありません。
- 計算精度は実装および使用する暦データ（JPL DE440s）の精度に依存します。

---

## 関連ドキュメント

- `LICENSE` — MIT ライセンス条文（法的効力）
- `LICENSE.ja.md` — MIT ライセンス日本語参考訳
- `references.html`（`docs/`）— 出典・参考文献一覧（書誌情報・DOI）

---

# Licensing Notes — 🍎 りんご力学 for Astrocalc (English)

*Last updated: 2026-06-13*

This document explains the license basis for Stella-JS-Astrocalc
and the license status of bundled dependencies and data.

The legally binding license text is in the `LICENSE` file.

---

## Project License

**MIT License** — Copyright (c) 2026 Takashi Shiga

All source code, HTML, and JavaScript in this project are under the MIT License.

---

## Basis for MIT License

### Independence from Swiss Ephemeris

- Has **never used or touched** any code from Swiss Ephemeris (AGPL)
- Planetary positions are computed via a custom BSP reader (`src/core/bsp-reader.js`)
  that reads JPL DE440s directly — no Swiss Ephemeris involvement at any layer
- **Independently implemented** from primary sources (standard spherical trigonometry,
  astronomical literature, and the author's own paper)

### Independent Implementation

All astrological and astronomical calculations are independently implemented from:

- Meeus "Astronomical Algorithms" — timescale conversion, GMST, coordinate transforms, houses
- Ptolemy "Tetrabiblos" — progressions, lots (definitions)
- Al-Biruni §483–539 — 16 Arabic lots (formulas)
- Gansten "Primary Directions" — spherical geometry derivation
- Lieske et al. 1977 · IAU 2006 · Fairhead-Bretagnon — precession, nutation, TDB correction
- Shiga, T. "Astrological Computation Formula Reference Derived from Spherical Geometry
  and Arithmetic" (Zenodo, 2026) DOI: 10.5281/zenodo.20509281 (CC BY-NC-SA 4.0)
  ※ This is the author's own paper documenting the mathematical basis of this project.
     The mathematical content (formulas, definitions) is implemented under MIT in this project.

---

## Bundled Dependencies and Data

### Stella-JS Core Library (bundled in `src/`)

All files: **MIT License**, Copyright (c) 2026 Takashi Shiga

### JPL DE440s Ephemeris (bundled as `data/catalogs/de440s.bsp`)

- **License: Public Domain** (NASA PDS)
- As a U.S. government work, no copyright restrictions apply.
- Redistribution and commercial use: unrestricted.

### KaTeX (via CDN, not bundled)

- **License: MIT** — Khan Academy
- Referenced via CDN only; not included in this repository.

### Nominatim / OpenStreetMap (API only, no data bundled)

- **License: ODbL 1.0** — OpenStreetMap Foundation
- Only the geocoding API is called; no OSM data is bundled.

---

## Disclaimer (in addition to MIT)

Calculation results produced by this project (planetary positions, house cusps, aspects, etc.)
are provided **for informational and verification purposes only** and are not warranted
as the basis for astrological or legal judgments.
