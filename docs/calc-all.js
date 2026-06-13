/**
 * calc-all.js — 全層計算トレースエンジン（表示ゼロ・全中間値出力）
 *
 * 目的:
 *   各計算ステップの「式・入力値・中間値・出力値・文献」を JSON に展開する。
 *   出力 JSON を AI に渡すことで、計算の連続性と正確性を検証できる。
 *
 * 出典:
 *   Layer A: Meeus "Astronomical Algorithms" 2nd ed.
 *             Ch.7（JD変換）/ Ch.23（光行差）/ Ch.27（歳差）/ Ch.33（光行時）
 *             JPL DE440s BSP（惑星暦）
 *   Layer B: Holden "The Elements of House Division"（ハウス幾何学定義）
 *             球面三角法（Placidus/Campanus/Regiomontanus 導出）
 *   Layer C: 球面弧長比較による区間判定（純粋算術）
 *   Layer D: Al-Biruni "Book of Instruction" §483–539（ロット定義）
 *             Ptolemy "Tetrabiblos"（フォーチュン・スピリット原典）
 *   Layer E: Lieske et al. 1977（歳差多項式）
 *             Indian Astronomical Ephemeris / Calendar Reform Committee 1955（Lahiri）
 *   Layer F: Ptolemy "Tetrabiblos"（プライマリー原典）
 *             Gansten "Primary Directions"（球面幾何導出）
 *             Naibod 1557（Solar Arc 速度定義）
 *
 * 設計原則:
 *   - 表示・DOM 操作なし（純粋計算のみ）
 *   - 副作用は calcAll() のみに集約（BSP ロード）
 *   - 各層は独立した内部関数（引数→戻り値のみ）
 *   - 各関数は { steps, values } を返す:
 *       steps  = 計算ステップ配列（label/ref/formula/inputs/value/unit）
 *       values = 後続層に渡す最終値オブジェクト
 *   - MIT ライセンス（Stella-JS に準ずる）/ Swiss Ephemeris 依存なし
 */

import { loadBsp, parseBsp }
  from './src/core/bsp-reader.js';
import { icrsToEcliptic, icrsToJ2000Ecliptic, normAngle, eclipticToEquatorial,
         altitudeAzimuth,
         applyAberration, applyLightDeflection }
  from './src/astro/coordinates.js';
import { dateToJd, jdUtcToTdb, jdUtcToTt, deltaTFromJd }
  from './src/core/timescale.js';
// precession.js のライブラリ関数は使わず、calc-all.js 内でインライン展開
import { housesPlacidus, housesCampanus, housesRegiomontanus,
         housesEqual, housesWholeSigns }
  from './src/astro/houses.js';
import { J2000_JD, JULIAN_CENTURY }
  from './src/core/constants.js';

// ── 定数 ─────────────────────────────────────────────────────────────
const AU_KM        = 149597870.7;          // 1 AU (km)
const C_KM_PER_S   = 299792.458;           // 光速 (km/s)
const C_KM_PER_DAY = C_KM_PER_S * 86400;  // 光速 (km/day)
const D2R          = Math.PI / 180;
const R2D          = 180 / Math.PI;

// ── ユーティリティ ────────────────────────────────────────────────────
const norm360   = x => ((x % 360) + 360) % 360;
const f6        = n => typeof n === 'number' ? parseFloat(n.toFixed(6)) : n;
const f3        = n => typeof n === 'number' ? parseFloat(n.toFixed(3)) : n;
const vecF      = v => ({ x: f3(v.x ?? v[0]), y: f3(v.y ?? v[1]), z: f3(v.z ?? v[2]) });

/** ステップオブジェクト生成ヘルパー */
function step(label, ref, formula, inputs, value, unit = '') {
  return { label, ref, formula, inputs: inputs ?? {}, value, unit };
}

// ─────────────────────────────────────────────────────────────────────
// LAYER A — A-1: 時刻系変換
// ─────────────────────────────────────────────────────────────────────

/**
 * 時刻系変換の全ステップをトレース（純粋関数）
 *
 * ライブラリ関数に委譲せず、各式をインラインで計算し
 * すべての中間値を steps[] に記録する。
 *
 * @returns {{ steps: object[], values: object }}
 */
function _traceTimescale(Y, Mo, D, hr, mn, sc) {
  // ──────────────────────────────────────────
  // JD(UTC) — グレゴリオ暦算術（Meeus Ch.7）
  // ──────────────────────────────────────────
  const a_val    = Math.floor((14 - Mo) / 12);
  const y_val    = Y + 4800 - a_val;
  const mp_val   = Mo + 12 * a_val - 3;
  const _t2_num  = 153 * mp_val + 2;
  const _t2_raw  = _t2_num / 5;
  const t2_floor = Math.floor(_t2_raw);           // floor((153m'+2)/5)
  const t3_val   = 365 * y_val;
  const t4_floor = Math.floor(y_val / 4);
  const t5_floor = Math.floor(y_val / 100);
  const t6_floor = Math.floor(y_val / 400);
  const jdn      = D + t2_floor + t3_val + t4_floor - t5_floor + t6_floor - 32045;
  const timeFrac = (hr + mn / 60 + sc / 3600) / 24;
  const jdUtc    = jdn - 0.5 + timeFrac;

  // ──────────────────────────────────────────
  // ΔT — 年（小数）を経由して IERS テーブル補間
  // ──────────────────────────────────────────
  const yearFrac = 2000 + (jdUtc - J2000_JD) / 365.25;
  const deltaT_s = deltaTFromJd(jdUtc);   // MODERN_DT テーブル線形補間（2017年以降）

  // ──────────────────────────────────────────
  // JD(TT)
  // ──────────────────────────────────────────
  const jdTt = jdUtc + deltaT_s / 86400;

  // ──────────────────────────────────────────
  // JD(TDB) — Fairhead & Bretagnon 1990 近似
  // TDB − TT = 0.001657·sin(M + 0.01671·sin M)  [秒]
  // M = 6.24006 + 628.302·T_TT   （地球の平均近点角、rad）
  // ──────────────────────────────────────────
  const T_tt       = (jdTt - J2000_JD) / JULIAN_CENTURY;
  const M_orb      = 6.24006 + 628.302 * T_tt;
  const sinM       = Math.sin(M_orb);
  const sinM_inner = Math.sin(M_orb + 0.01671 * sinM);
  const delta_tdb_s = 0.001657 * sinM_inner;
  const jdTdb      = jdTt + delta_tdb_s / 86400;

  // ──────────────────────────────────────────
  // T（ユリウス世紀数）
  // ──────────────────────────────────────────
  const T = (jdTdb - J2000_JD) / JULIAN_CENTURY;

  const REF_JD  = 'Meeus "Astronomical Algorithms" 2nd ed. Ch.7 式(7.1)（グレゴリオ暦）';
  const REF_DT  = 'IERS Bulletin A / MODERN_DT テーブル線形補間（2017年以降の実測値）';
  const REF_TDB = 'Fairhead & Bretagnon 1990（TDB−TT 近似式）/ Meeus Ch.10';

  return {
    steps: [
      // ── JD(UTC) 算術 ─────────────────────────
      step('a = floor((14 − Mo) / 12)',
        REF_JD,
        `floor((14 − ${Mo}) / 12) = floor(${(14 - Mo) / 12}) = ${a_val}`,
        { Y, Mo }, a_val, ''),
      step('y = Y + 4800 − a',
        REF_JD,
        `${Y} + 4800 − ${a_val} = ${y_val}`,
        { Y, a: a_val }, y_val, ''),
      step("m' = Mo + 12a − 3",
        REF_JD,
        `${Mo} + 12×${a_val} − 3 = ${mp_val}`,
        { Mo, a: a_val }, mp_val, ''),
      step("floor((153m' + 2) / 5)  ← 月ごとの累積日数",
        REF_JD,
        `153×${mp_val} + 2 = ${_t2_num};  ${_t2_num} / 5 = ${parseFloat(_t2_raw.toFixed(6))};  floor = ${t2_floor}`,
        { mp: mp_val }, t2_floor, ''),
      step('365 × y',
        REF_JD,
        `365 × ${y_val} = ${t3_val}`,
        { y: y_val }, t3_val, ''),
      step('floor(y / 4)  ← 4年閏年',
        REF_JD,
        `floor(${y_val} / 4) = floor(${parseFloat((y_val / 4).toFixed(6))}) = ${t4_floor}`,
        { y: y_val }, t4_floor, ''),
      step('floor(y / 100)  ← 100年例外',
        REF_JD,
        `floor(${y_val} / 100) = ${t5_floor}`,
        { y: y_val }, t5_floor, ''),
      step('floor(y / 400)  ← 400年復活',
        REF_JD,
        `floor(${y_val} / 400) = ${t6_floor}`,
        { y: y_val }, t6_floor, ''),
      step('JDN（ユリウス通日整数部）',
        REF_JD,
        `D + floor((153m'+2)/5) + 365y + floor(y/4) − floor(y/100) + floor(y/400) − 32045` +
        ` = ${D} + ${t2_floor} + ${t3_val} + ${t4_floor} − ${t5_floor} + ${t6_floor} − 32045 = ${jdn}`,
        { D, t2: t2_floor, t3: t3_val, t4: t4_floor, t5: t5_floor, t6: t6_floor }, jdn, ''),
      step('timeFrac = (hr + mn/60 + sc/3600) / 24',
        REF_JD,
        `(${hr} + ${mn}/60 + ${sc}/3600) / 24 = ${parseFloat(timeFrac.toFixed(9))}`,
        { hr, mn, sc }, parseFloat(timeFrac.toFixed(9)), ''),
      step('JD(UTC) = JDN − 0.5 + timeFrac',
        REF_JD,
        `${jdn} − 0.5 + ${parseFloat(timeFrac.toFixed(9))} = ${f6(jdUtc)}`,
        { jdn, timeFrac: parseFloat(timeFrac.toFixed(9)) },
        f6(jdUtc), '日（ユリウス日）'),
      // ── ΔT ─────────────────────────────────
      step('year（小数年）= 2000 + (JD(UTC) − J2000_JD) / 365.25',
        REF_DT,
        `2000 + (${f6(jdUtc)} − 2451545.0) / 365.25 = ${parseFloat(yearFrac.toFixed(6))}`,
        { jdUtc: f6(jdUtc), J2000_JD },
        parseFloat(yearFrac.toFixed(6)), '年（小数）'),
      step('ΔT（TT − UTC）— IERS 実測テーブルから線形補間',
        REF_DT,
        'MODERN_DT[year] の線形補間  ← 2017年以降は Espenak 多項式より精密な IERS 実測値を使用',
        { year: parseFloat(yearFrac.toFixed(6)) },
        f6(deltaT_s), '秒'),
      // ── JD(TT) ─────────────────────────────
      step('JD(TT) = JD(UTC) + ΔT / 86400',
        'IAU 定義: TT = UTC + ΔT',
        `${f6(jdUtc)} + ${f6(deltaT_s)} / 86400 = ${f6(jdUtc)} + ${parseFloat((deltaT_s / 86400).toFixed(9))} = ${parseFloat(jdTt.toFixed(9))}`,
        { jdUtc: f6(jdUtc), deltaT_s: f6(deltaT_s) },
        parseFloat(jdTt.toFixed(9)), '日'),
      // ── JD(TDB) ────────────────────────────
      step('T_TT = (JD(TT) − J2000_JD) / 36525',
        REF_TDB,
        `(${parseFloat(jdTt.toFixed(9))} − 2451545.0) / 36525 = ${parseFloat(T_tt.toFixed(11))}`,
        { jdTt: parseFloat(jdTt.toFixed(9)), J2000_JD },
        parseFloat(T_tt.toFixed(11)), 'ユリウス世紀'),
      step('M（地球の平均近点角）= 6.24006 + 628.302 × T_TT',
        REF_TDB,
        `6.24006 + 628.302 × ${parseFloat(T_tt.toFixed(11))} = ${parseFloat(M_orb.toFixed(8))}`,
        { T_tt: parseFloat(T_tt.toFixed(11)) },
        parseFloat(M_orb.toFixed(8)), 'rad'),
      step('sin M',
        REF_TDB,
        `sin(${parseFloat(M_orb.toFixed(8))}) = ${parseFloat(sinM.toFixed(9))}`,
        { M_rad: parseFloat(M_orb.toFixed(8)) },
        parseFloat(sinM.toFixed(9)), ''),
      step('sin(M + 0.01671·sin M)',
        REF_TDB,
        `sin(${parseFloat(M_orb.toFixed(8))} + 0.01671 × ${parseFloat(sinM.toFixed(9))}) = ${parseFloat(sinM_inner.toFixed(9))}`,
        { M_rad: parseFloat(M_orb.toFixed(8)), sinM: parseFloat(sinM.toFixed(9)) },
        parseFloat(sinM_inner.toFixed(9)), ''),
      step('δ = 0.001657 × sin(M + 0.01671·sin M)  [TDB − TT]',
        REF_TDB,
        `0.001657 × ${parseFloat(sinM_inner.toFixed(9))} = ${parseFloat(delta_tdb_s.toFixed(9))}`,
        { sinM_inner: parseFloat(sinM_inner.toFixed(9)) },
        parseFloat(delta_tdb_s.toFixed(9)), '秒'),
      step('JD(TDB) = JD(TT) + δ / 86400',
        REF_TDB,
        `${parseFloat(jdTt.toFixed(9))} + ${parseFloat(delta_tdb_s.toFixed(9))} / 86400 = ${parseFloat(jdTdb.toFixed(9))}`,
        { jdTt: parseFloat(jdTt.toFixed(9)), delta_s: parseFloat(delta_tdb_s.toFixed(9)) },
        parseFloat(jdTdb.toFixed(9)), '日'),
      // ── T ───────────────────────────────────
      step('T（ユリウス世紀数、J2000.0 起点）',
        'Meeus Ch.22 式(22.1)',
        `(JD(TDB) − 2451545.0) / 36525 = (${parseFloat(jdTdb.toFixed(9))} − 2451545.0) / 36525 = ${f6(T)}`,
        { jdTdb: parseFloat(jdTdb.toFixed(9)), J2000_JD },
        f6(T), 'ユリウス世紀'),
    ],
    values: { jdUtc, jdTt, jdTdb, deltaT_s, T, yearFrac },
  };
}

// ─────────────────────────────────────────────────────────────────────
// LAYER A — A-2〜A-6: 惑星位置計算（1天体）
// ─────────────────────────────────────────────────────────────────────

/**
 * 単一天体の視位置計算トレース（純粋関数）
 *
 * ステップ:
 *   A-2a  BSP 幾何位置（地心 ICRS）
 *   A-2b  幾何距離
 *   A-3   光行時 τ
 *   A-4   光行時補正後の測心 ICRS
 *   A-5   光偏差補正（太陽以外）
 *   A-6   年周光行差補正
 *   A-7   of-date 黄道座標（歳差 + 章動）
 */
function _tracePlanetPos(bsp, naif, name, jdTdb, earthSsb, sunSsb, earthVel) {
  const steps = [];

  // A-2a: 幾何位置（光行時補正前）
  const geoPos  = bsp.computePosition(naif, 399, jdTdb);
  const geoDist = Math.sqrt(geoPos[0] ** 2 + geoPos[1] ** 2 + geoPos[2] ** 2);
  steps.push(step(
    'A-2a: 幾何位置 ICRS（地心、光行時補正前）',
    'JPL DE440s BSP / Stella-JS bsp-reader.js computePosition()',
    `bsp.computePosition(${naif}, 399, jdTdb)  ← SSB 経由チェーン合成`,
    { naif, center: 399, jdTdb: f6(jdTdb) },
    { x: f3(geoPos[0]), y: f3(geoPos[1]), z: f3(geoPos[2]) }, 'km',
  ));

  // A-2b: 幾何距離
  steps.push(step(
    'A-2b: 幾何距離',
    'ユークリッド距離',
    'r = √(x² + y² + z²)',
    { x: f3(geoPos[0]), y: f3(geoPos[1]), z: f3(geoPos[2]) },
    { km: f3(geoDist), au: f6(geoDist / AU_KM) }, 'km / AU',
  ));

  // A-3: 光行時
  const tau_day = geoDist / C_KM_PER_DAY;
  const tau_s   = tau_day * 86400;
  steps.push(step(
    'A-3: 光行時 τ',
    'Meeus "Astronomical Algorithms" Ch.33',
    'τ = r / c',
    { r_km: f3(geoDist), c_km_per_s: C_KM_PER_S },
    { seconds: f6(tau_s), days: f6(tau_day) }, '秒',
  ));

  // A-4: 光行時補正後の測心 ICRS
  const retardedSsb = bsp.computePosition(naif, 0, jdTdb - tau_day);
  let ax = retardedSsb[0] - earthSsb[0];
  let ay = retardedSsb[1] - earthSsb[1];
  let az = retardedSsb[2] - earthSsb[2];
  steps.push(step(
    'A-4: 光行時補正後の測心 ICRS ベクトル',
    'Meeus Ch.33 — 遅延時刻 (jdTdb − τ) での天体位置から地球位置を差し引く',
    'bsp(naif, 0, jdTdb − τ) − bsp(399, 0, jdTdb)',
    { jdRetarded: f6(jdTdb - tau_day) },
    { x: f3(ax), y: f3(ay), z: f3(az) }, 'km',
  ));

  // A-5: 光偏差補正
  if (naif !== 10) {
    const sunVx = sunSsb[0] - earthSsb[0];
    const sunVy = sunSsb[1] - earthSsb[1];
    const sunVz = sunSsb[2] - earthSsb[2];
    const ld = applyLightDeflection(ax, ay, az, sunVx, sunVy, sunVz);
    steps.push(step(
      'A-5: 光偏差補正（一般相対性理論）',
      'IAU 相対論的光偏差 / Murray 1981 / SOFA',
      'applyLightDeflection(u, sunVec)',
      { ax: f3(ax), ay: f3(ay), az: f3(az),
        sunVx: f3(sunVx), sunVy: f3(sunVy), sunVz: f3(sunVz) },
      { x: f6(ld.x), y: f6(ld.y), z: f6(ld.z) }, '（単位ベクトル）',
    ));
    ax = ld.x; ay = ld.y; az = ld.z;
  } else {
    steps.push(step(
      'A-5: 光偏差補正',
      'IAU',
      '（太陽自体には光偏差を適用しない — スキップ）',
      {}, null, '',
    ));
  }

  // A-6: 年周光行差
  const ab = applyAberration(ax, ay, az, earthVel.vx, earthVel.vy, earthVel.vz);
  steps.push(step(
    'A-6: 年周光行差補正（速度ベクトル法）',
    'Meeus Ch.23 / 速度ベクトル法（精度 < 0.001"）',
    "u' = (u + β) / (1 + u·β)  ← β = v_earth / c",
    { ax: f6(ax), ay: f6(ay), az: f6(az),
      vx_km_day: f3(earthVel.vx), vy_km_day: f3(earthVel.vy), vz_km_day: f3(earthVel.vz) },
    { x: f6(ab.x), y: f6(ab.y), z: f6(ab.z) }, '（単位ベクトル）',
  ));
  ax = ab.x; ay = ab.y; az = ab.z;

  // A-6.5: ICRS → J2000.0 黄道座標（歳差なし、ε₀ のみ）
  // layer_a.html A-3 相当：of-date 変換前の中間値として J2000 黄経を記録
  const eclJ2000 = icrsToJ2000Ecliptic(ax, ay, az);
  steps.push(step(
    'A-6.5: ICRS → J2000.0 黄道（歳差なし、ε₀ のみ適用）',
    'Meeus "Astronomical Algorithms" Ch.1 / IAU J2000.0 基準面（ε₀ = 84381.406″ = 23.4392794°）',
    'λ_J2000 = atan2(y·cosε₀ + z·sinε₀, x)  ← 歳差・章動補正なし',
    { ax: f6(ax), ay: f6(ay), az: f6(az),
      eps0_deg: 23.4392794 },
    { lon_J2000_deg: f6(eclJ2000.lon), lat_J2000_deg: f6(eclJ2000.lat) },
    '度（J2000.0 黄経・黄緯）',
  ));

  // A-7: ICRS → of-date 黄道座標（歳差 + 章動 77項）
  const ecl = icrsToEcliptic(ax, ay, az, jdTdb);
  steps.push(step(
    'A-7: ICRS → of-date 黄道座標（歳差 + 章動）',
    'Lieske et al. 1977 歳差多項式 / IAU 章動理論 77項',
    'icrsToEcliptic(ax, ay, az, jdTdb)  — 歳差行列 × 章動行列 × ICRS',
    { ax: f6(ax), ay: f6(ay), az: f6(az), jdTdb: f6(jdTdb) },
    { lon_deg: f6(ecl.lon), lat_deg: f6(ecl.lat) }, '度（of-date 黄経・黄緯）',
  ));

  return {
    name,
    naif,
    steps,
    values: {
      lon:    ecl.lon,
      lat:    ecl.lat,
      distAu: geoDist / AU_KM,
      tau_s,
      lightDeflection: naif !== 10,
    },
  };
}

// 計算対象惑星リスト
const PLANET_LIST = [
  { naif: 10,  name: '太陽 ☉',  key: 'sun'     },
  { naif: 301, name: '月 ☽',    key: 'moon'    },
  { naif: 1,   name: '水星 ☿',  key: 'mercury' },
  { naif: 2,   name: '金星 ♀',  key: 'venus'   },
  { naif: 4,   name: '火星 ♂',  key: 'mars'    },
  { naif: 5,   name: '木星 ♃',  key: 'jupiter' },
  { naif: 6,   name: '土星 ♄',  key: 'saturn'  },
];

/**
 * Layer A 全体トレース
 */
function _traceLayerA(bsp, ts) {
  const { jdTdb } = ts.values;

  // 地球・太陽の SSB 起点位置（光偏差・光行差の基準）
  const earthSsb = bsp.computePosition(399, 0, jdTdb);
  const sunSsb   = bsp.computePosition(10,  0, jdTdb);

  // 地球速度（中央差分 Δt = 0.5s; 光行差用）
  const DT = 0.5 / 86400;
  const eP = bsp.computePosition(399, 0, jdTdb + DT);
  const eM = bsp.computePosition(399, 0, jdTdb - DT);
  const earthVel = {
    vx: (eP[0] - eM[0]) / (2 * DT),
    vy: (eP[1] - eM[1]) / (2 * DT),
    vz: (eP[2] - eM[2]) / (2 * DT),
  };

  // 補助データの記録（後続層の参照用）
  const earthVelSteps = [
    step(
      '地球速度ベクトル（光行差用）',
      '中央差分近似 (Δt = 0.5 s)',
      'v = [bsp(399,0,jdTdb+Δt) − bsp(399,0,jdTdb−Δt)] / (2Δt)',
      { jdTdb: f6(jdTdb), dt_s: 0.5 },
      { vx_km_day: f3(earthVel.vx), vy_km_day: f3(earthVel.vy), vz_km_day: f3(earthVel.vz) },
      'km/day',
    ),
  ];

  // 各惑星を計算
  const planets = {};
  for (const { naif, name, key } of PLANET_LIST) {
    planets[key] = _tracePlanetPos(bsp, naif, name, jdTdb, earthSsb, sunSsb, earthVel);
  }

  return {
    earthVelocity: { steps: earthVelSteps, values: earthVel },
    planets,
  };
}

// ─────────────────────────────────────────────────────────────────────
// LAYER B — 角度・ハウス計算
// ─────────────────────────────────────────────────────────────────────

/**
 * ハウスオブジェクト { cusps: number[12] } から { h1..h12 } を取り出す。
 * Stella-JS houses.js は 0-indexed 配列を返す:
 *   cusps[0]=H1(ASC), cusps[3]=H4(IC), cusps[6]=H7(DESC), cusps[9]=H10(MC)
 */
function _extractCusps(obj) {
  const c = obj.cusps ?? obj;
  const r = {};
  for (let i = 0; i < 12; i++) r[`h${i + 1}`] = f6(c[i]);  // 0-indexed
  return r;
}

/**
 * Layer B トレース — 角度 + 全ハウスシステム（純粋関数）
 *
 * ε（黄道傾斜角）と RAMC（グリニッジ恒星時 → 地方恒星時）は
 * ライブラリ関数に委譲せず、各式をインラインで計算して中間値を記録する。
 */
function _traceLayerB(jdUtc, jdTdb, lat, lon) {
  // ──────────────────────────────────────────────────────────────
  // ε（IAU 2006 / Capitaine et al. 2003 五次多項式）
  // ε(T) = 84381.406 − 46.836769T − 0.0001831T²
  //         + 0.00200340T³ − 0.000000576T⁴ − 0.0000000434T⁵  [arcsec]
  // ──────────────────────────────────────────────────────────────
  const T_tdb  = (jdTdb - J2000_JD) / JULIAN_CENTURY;
  const T2t    = T_tdb  * T_tdb;
  const T3t    = T2t    * T_tdb;
  const T4t    = T3t    * T_tdb;
  const T5t    = T4t    * T_tdb;
  const eps_c0 =  84381.406;
  const eps_c1 = -46.836769   * T_tdb;
  const eps_c2 = -0.0001831   * T2t;
  const eps_c3 =  0.00200340  * T3t;
  const eps_c4 = -0.000000576 * T4t;
  const eps_c5 = -0.0000000434 * T5t;
  const epsArcsec = eps_c0 + eps_c1 + eps_c2 + eps_c3 + eps_c4 + eps_c5;
  const eps    = epsArcsec / 3600.0;

  // ──────────────────────────────────────────────────────────────
  // RAMC（GMST → LST）
  // GMST = 280.46061837 + 360.98564736629·d + 0.000387933·T² − T³/38710000
  // T は JD(UTC) 基準（Meeus Ch.12）
  // ──────────────────────────────────────────────────────────────
  const d_utc    = jdUtc - J2000_JD;
  const T_utc    = d_utc / JULIAN_CENTURY;
  const T2_utc   = T_utc * T_utc;
  const T3_utc   = T2_utc * T_utc;
  const gmst_c0  = 280.46061837;
  const gmst_c1  = 360.98564736629 * d_utc;
  const gmst_c2  = 0.000387933 * T2_utc;
  const gmst_c3  = -T3_utc / 38710000.0;
  const gmstRaw  = gmst_c0 + gmst_c1 + gmst_c2 + gmst_c3;
  const gmstDeg  = norm360(gmstRaw);
  const lstDeg   = gmstDeg + lon;
  const ramc     = norm360(lstDeg);

  // ──────────────────────────────────────────────────────────────
  // MC / ASC — 球面三角法
  // ──────────────────────────────────────────────────────────────
  const ramcR   = ramc * D2R;
  const epsR    = eps  * D2R;
  const latR    = lat  * D2R;
  const sinRAMC = Math.sin(ramcR);
  const cosRAMC = Math.cos(ramcR);
  const sinEps  = Math.sin(epsR);
  const cosEps  = Math.cos(epsR);
  const tanLat  = Math.tan(latR);

  // MC = atan2(sin RAMC,  cos RAMC · cos ε)
  const mc_num  = sinRAMC;
  const mc_den  = cosRAMC * cosEps;
  const mc      = norm360(Math.atan2(mc_num, mc_den) * R2D);

  // ASC = atan2(cos RAMC,  −sin RAMC · cos ε − tan φ · sin ε)
  const asc_num = cosRAMC;
  const asc_den = -sinRAMC * cosEps - tanLat * sinEps;
  const asc     = norm360(Math.atan2(asc_num, asc_den) * R2D);

  const REF_EPS  = 'Capitaine et al. 2003 / IAU 2006 Resolution B1 / Meeus Ch.22';
  const REF_GMST = 'Meeus "Astronomical Algorithms" 2nd ed. Ch.12 式(12.4)';
  const REF_MC   = 'Holden "The Elements of House Division" Ch.1 / 球面三角法';

  // ── 角度ステップ ────────────────────────────────────────
  const anglesSteps = [
    // ── ε 多項式 ──
    step('T（ユリウス世紀数、JD(TDB) 基準）',
      REF_EPS,
      `(${f6(jdTdb)} − 2451545.0) / 36525 = ${parseFloat(T_tdb.toFixed(11))}`,
      { jdTdb: f6(jdTdb) }, parseFloat(T_tdb.toFixed(11)), 'ユリウス世紀'),
    step('T²', REF_EPS, `${parseFloat(T_tdb.toFixed(11))}² = ${parseFloat(T2t.toFixed(13))}`,
      { T: parseFloat(T_tdb.toFixed(11)) }, parseFloat(T2t.toFixed(13)), ''),
    step('T³', REF_EPS, `${parseFloat(T_tdb.toFixed(11))}³ = ${parseFloat(T3t.toFixed(15))}`,
      { T: parseFloat(T_tdb.toFixed(11)) }, parseFloat(T3t.toFixed(15)), ''),
    step('T⁴', REF_EPS, `${parseFloat(T_tdb.toFixed(11))}⁴ = ${parseFloat(T4t.toFixed(17))}`,
      { T: parseFloat(T_tdb.toFixed(11)) }, parseFloat(T4t.toFixed(17)), ''),
    step('T⁵', REF_EPS, `${parseFloat(T_tdb.toFixed(11))}⁵ = ${parseFloat(T5t.toFixed(19))}`,
      { T: parseFloat(T_tdb.toFixed(11)) }, parseFloat(T5t.toFixed(19)), ''),
    step('ε 第0項: 84381.406″', REF_EPS,
      '84381.406  （J2000.0 における黄道傾斜角 ε₀）',
      {}, parseFloat(eps_c0.toFixed(6)), '″'),
    step('ε 第1項: −46.836769″ × T', REF_EPS,
      `-46.836769 × ${parseFloat(T_tdb.toFixed(11))} = ${parseFloat(eps_c1.toFixed(8))}`,
      { T: parseFloat(T_tdb.toFixed(11)) }, parseFloat(eps_c1.toFixed(8)), '″'),
    step('ε 第2項: −0.0001831″ × T²', REF_EPS,
      `-0.0001831 × ${parseFloat(T2t.toFixed(13))} = ${parseFloat(eps_c2.toFixed(12))}`,
      { T2: parseFloat(T2t.toFixed(13)) }, parseFloat(eps_c2.toFixed(12)), '″'),
    step('ε 第3項: +0.00200340″ × T³', REF_EPS,
      `+0.00200340 × ${parseFloat(T3t.toFixed(15))} = ${parseFloat(eps_c3.toFixed(14))}`,
      { T3: parseFloat(T3t.toFixed(15)) }, parseFloat(eps_c3.toFixed(14)), '″'),
    step('ε 第4項: −0.000000576″ × T⁴', REF_EPS,
      `-0.000000576 × ${parseFloat(T4t.toFixed(17))} = ${parseFloat(eps_c4.toFixed(18))}`,
      { T4: parseFloat(T4t.toFixed(17)) }, parseFloat(eps_c4.toFixed(18)), '″'),
    step('ε 第5項: −0.0000000434″ × T⁵', REF_EPS,
      `-0.0000000434 × ${parseFloat(T5t.toFixed(19))} = ${parseFloat(eps_c5.toFixed(19))}`,
      { T5: parseFloat(T5t.toFixed(19)) }, parseFloat(eps_c5.toFixed(19)), '″'),
    step('ε（arcsec 合計）',
      REF_EPS,
      `${parseFloat(eps_c0.toFixed(6))} + (${parseFloat(eps_c1.toFixed(8))}) + ... = ${parseFloat(epsArcsec.toFixed(8))}`,
      { terms: [eps_c0, eps_c1, eps_c2, eps_c3, eps_c4, eps_c5].map(v => parseFloat(v.toFixed(8))) },
      parseFloat(epsArcsec.toFixed(8)), '″'),
    step('ε（度）= ε_arcsec / 3600',
      REF_EPS,
      `${parseFloat(epsArcsec.toFixed(8))} / 3600 = ${f6(eps)}`,
      { epsArcsec: parseFloat(epsArcsec.toFixed(8)) }, f6(eps), '度'),
    // ── GMST → RAMC ──
    step('d = JD(UTC) − J2000_JD（J2000.0 からの経過日数）',
      REF_GMST,
      `${f6(jdUtc)} − 2451545.0 = ${parseFloat(d_utc.toFixed(6))}`,
      { jdUtc: f6(jdUtc) }, parseFloat(d_utc.toFixed(6)), '日'),
    step('T（UTC 基準）= d / 36525',
      REF_GMST,
      `${parseFloat(d_utc.toFixed(6))} / 36525 = ${parseFloat(T_utc.toFixed(11))}`,
      { d: parseFloat(d_utc.toFixed(6)) }, parseFloat(T_utc.toFixed(11)), 'ユリウス世紀'),
    step('T²（UTC 基準）', REF_GMST,
      `${parseFloat(T_utc.toFixed(11))}² = ${parseFloat(T2_utc.toFixed(13))}`,
      { T: parseFloat(T_utc.toFixed(11)) }, parseFloat(T2_utc.toFixed(13)), ''),
    step('T³（UTC 基準）', REF_GMST,
      `${parseFloat(T_utc.toFixed(11))}³ = ${parseFloat(T3_utc.toFixed(15))}`,
      { T: parseFloat(T_utc.toFixed(11)) }, parseFloat(T3_utc.toFixed(15)), ''),
    step('GMST 第0項: 280.46061837°', REF_GMST,
      '280.46061837  （J2000.0 における GMST）', {}, 280.46061837, '度'),
    step('GMST 第1項: 360.98564736629 × d', REF_GMST,
      `360.98564736629 × ${parseFloat(d_utc.toFixed(6))} = ${parseFloat(gmst_c1.toFixed(6))}`,
      { d: parseFloat(d_utc.toFixed(6)) }, parseFloat(gmst_c1.toFixed(6)), '度'),
    step('GMST 第2項: 0.000387933 × T²', REF_GMST,
      `0.000387933 × ${parseFloat(T2_utc.toFixed(13))} = ${parseFloat(gmst_c2.toFixed(11))}`,
      { T2: parseFloat(T2_utc.toFixed(13)) }, parseFloat(gmst_c2.toFixed(11)), '度'),
    step('GMST 第3項: −T³ / 38710000', REF_GMST,
      `−${parseFloat(T3_utc.toFixed(15))} / 38710000 = ${parseFloat(gmst_c3.toFixed(15))}`,
      { T3: parseFloat(T3_utc.toFixed(15)) }, parseFloat(gmst_c3.toFixed(15)), '度'),
    step('GMST（生）= 各項の合計', REF_GMST,
      `${parseFloat(gmst_c0.toFixed(8))} + ${parseFloat(gmst_c1.toFixed(8))} + ${parseFloat(gmst_c2.toFixed(8))} + (${parseFloat(gmst_c3.toFixed(8))}) = ${parseFloat(gmstRaw.toFixed(6))}`,
      { c0: 280.46061837, c1: parseFloat(gmst_c1.toFixed(8)), c2: parseFloat(gmst_c2.toFixed(11)), c3: parseFloat(gmst_c3.toFixed(15)) },
      parseFloat(gmstRaw.toFixed(6)), '度（正規化前）'),
    step('GMST（mod 360°）', REF_GMST,
      `norm360(${parseFloat(gmstRaw.toFixed(6))}) = ${f6(gmstDeg)}`,
      { gmstRaw: parseFloat(gmstRaw.toFixed(6)) }, f6(gmstDeg), '度'),
    step('LST = GMST + λ（東経）', REF_GMST,
      `${f6(gmstDeg)} + ${f6(lon)} = ${parseFloat(lstDeg.toFixed(6))}`,
      { gmstDeg: f6(gmstDeg), lon: f6(lon) }, parseFloat(lstDeg.toFixed(6)), '度'),
    step('RAMC = LST mod 360°', REF_GMST,
      `norm360(${parseFloat(lstDeg.toFixed(6))}) = ${f6(ramc)}`,
      { lstDeg: parseFloat(lstDeg.toFixed(6)) }, f6(ramc), '度'),
    // ── MC ──
    step('sin RAMC', REF_MC,
      `sin(${f6(ramc)}° × π/180) = ${parseFloat(sinRAMC.toFixed(9))}`,
      { ramc_deg: f6(ramc) }, parseFloat(sinRAMC.toFixed(9)), ''),
    step('cos RAMC', REF_MC,
      `cos(${f6(ramc)}° × π/180) = ${parseFloat(cosRAMC.toFixed(9))}`,
      { ramc_deg: f6(ramc) }, parseFloat(cosRAMC.toFixed(9)), ''),
    step('sin ε', REF_MC,
      `sin(${f6(eps)}° × π/180) = ${parseFloat(sinEps.toFixed(9))}`,
      { eps_deg: f6(eps) }, parseFloat(sinEps.toFixed(9)), ''),
    step('cos ε', REF_MC,
      `cos(${f6(eps)}° × π/180) = ${parseFloat(cosEps.toFixed(9))}`,
      { eps_deg: f6(eps) }, parseFloat(cosEps.toFixed(9)), ''),
    step('MC 分子（y）= sin RAMC', REF_MC,
      `= ${parseFloat(sinRAMC.toFixed(9))}`,
      { sinRAMC: parseFloat(sinRAMC.toFixed(9)) }, parseFloat(mc_num.toFixed(9)), ''),
    step('MC 分母（x）= cos RAMC × cos ε', REF_MC,
      `${parseFloat(cosRAMC.toFixed(9))} × ${parseFloat(cosEps.toFixed(9))} = ${parseFloat(mc_den.toFixed(9))}`,
      { cosRAMC: parseFloat(cosRAMC.toFixed(9)), cosEps: parseFloat(cosEps.toFixed(9)) },
      parseFloat(mc_den.toFixed(9)), ''),
    step('MC = atan2(y, x) → norm360°', REF_MC,
      `atan2(${parseFloat(mc_num.toFixed(9))}, ${parseFloat(mc_den.toFixed(9))}) × 180/π → mod 360° = ${f6(mc)}`,
      { y: parseFloat(mc_num.toFixed(9)), x: parseFloat(mc_den.toFixed(9)) }, f6(mc), '度'),
    step('IC = (MC + 180°) mod 360°', 'MC の対向点',
      `(${f6(mc)} + 180°) mod 360° = ${f6(norm360(mc + 180))}`,
      { mc_deg: f6(mc) }, f6(norm360(mc + 180)), '度'),
    // ── ASC ──
    step('tan φ（観測地緯度）', REF_MC,
      `tan(${f6(lat)}° × π/180) = ${parseFloat(tanLat.toFixed(9))}`,
      { lat_deg: f6(lat) }, parseFloat(tanLat.toFixed(9)), ''),
    step('ASC 分子（y）= cos RAMC', REF_MC,
      `= ${parseFloat(cosRAMC.toFixed(9))}`,
      { cosRAMC: parseFloat(cosRAMC.toFixed(9)) }, parseFloat(asc_num.toFixed(9)), ''),
    step('ASC 分母（x）= −sin RAMC × cos ε − tan φ × sin ε', REF_MC,
      `−${parseFloat(sinRAMC.toFixed(9))} × ${parseFloat(cosEps.toFixed(9))} − ${parseFloat(tanLat.toFixed(9))} × ${parseFloat(sinEps.toFixed(9))} = ${parseFloat(asc_den.toFixed(9))}`,
      { sinRAMC: parseFloat(sinRAMC.toFixed(9)), cosEps: parseFloat(cosEps.toFixed(9)), tanLat: parseFloat(tanLat.toFixed(9)), sinEps: parseFloat(sinEps.toFixed(9)) },
      parseFloat(asc_den.toFixed(9)), ''),
    step('ASC = atan2(y, x) → norm360°', REF_MC,
      `atan2(${parseFloat(asc_num.toFixed(9))}, ${parseFloat(asc_den.toFixed(9))}) × 180/π → mod 360° = ${f6(asc)}`,
      { y: parseFloat(asc_num.toFixed(9)), x: parseFloat(asc_den.toFixed(9)) }, f6(asc), '度'),
    step('DESC = (ASC + 180°) mod 360°', 'ASC の対向点',
      `(${f6(asc)} + 180°) mod 360° = ${f6(norm360(asc + 180))}`,
      { asc_deg: f6(asc) }, f6(norm360(asc + 180)), '度'),
  ];

  const anglesValues = {
    ramc, obliquity: eps,
    mc, ic:   norm360(mc + 180),
    asc, desc: norm360(asc + 180),
  };

  // ── ハウスシステム ────────────────────────────────────────

  // Placidus
  const placRaw = housesPlacidus(jdUtc, lat, lon);
  const placVal = _extractCusps(placRaw);
  const plac = {
    algorithm: 'Placidus — 日周円の三等分点と黄道の交点（Newton 法）',
    ref: 'Holden "The Elements of House Division" Ch.5 / Placidus de Titis 1650',
    inputs: { ramc_deg: f6(ramc), eps_deg: f6(eps), lat_deg: f6(lat) },
    condition: '各ハウスカスプ P について: 半弧 SA(P) が RAMC から指定分率の位置に来るよう解く',
    values: placVal,
  };

  // Campanus
  const campRaw = housesCampanus(jdUtc, lat, lon);
  const campVal = _extractCusps(campRaw);
  const camp = {
    algorithm: 'Campanus — 子午線圏（Prime Vertical）の均等 30° 分割点と黄道の交点',
    ref: 'Holden Ch.7 / Campanus de Novara ~1260',
    inputs: { ramc_deg: f6(ramc), eps_deg: f6(eps), lat_deg: f6(lat) },
    condition: 'n 番目のカスプ: 第 1 垂直圏上の (RAMC + n×30°) の方向と黄道の交点',
    values: campVal,
  };

  // Regiomontanus
  const regiRaw = housesRegiomontanus(jdUtc, lat, lon);
  const regiVal = _extractCusps(regiRaw);
  const regi = {
    algorithm: 'Regiomontanus — 天の赤道の均等 30° 分割と子午線・地平線経由で黄道へ投影',
    ref: 'Holden Ch.6 / Regiomontanus 1474',
    inputs: { ramc_deg: f6(ramc), eps_deg: f6(eps), lat_deg: f6(lat) },
    condition: 'n 番目のカスプ: 赤道上の (RAMC + n×30°) と天の北極・天頂を通る大円と黄道の交点',
    values: regiVal,
  };

  // Equal
  const equRaw = housesEqual(jdUtc, lat, lon);
  const equVal = _extractCusps(equRaw);
  const equ = {
    algorithm: 'Equal House — ASC から 30° 均等分割',
    ref: 'Holden Ch.2',
    inputs: { asc_deg: f6(asc) },
    condition: 'H(n) = (ASC + (n−1)×30°) mod 360°',
    steps: Array.from({ length: 12 }, (_, i) => ({
      house: i + 1,
      formula: `(${f6(asc)} + ${i * 30}°) mod 360°`,
      value: f6(norm360(asc + i * 30)),
    })),
    values: equVal,
  };

  // Whole Signs
  const whlRaw = housesWholeSigns(jdUtc, lat, lon);
  const whlVal = _extractCusps(whlRaw);
  const whl = {
    algorithm: 'Whole Sign — ASC の星座を第1ハウスとして 12 星座を割り当て',
    ref: 'Holden Ch.3 / Hellenistic astrology',
    inputs: { asc_deg: f6(asc) },
    condition: 'H1 = 先頭の星座境界（ASC の星座 × 30°）、以後 30° 刻み',
    values: whlVal,
  };

  return {
    angles: { steps: anglesSteps, values: anglesValues },
    houses: {
      placidus:      plac,
      campanus:      camp,
      regiomontanus: regi,
      equal:         equ,
      wholeSigns:    whl,
    },
  };
}

// ─────────────────────────────────────────────────────────────────────
// LAYER C — ハウス帰属
// ─────────────────────────────────────────────────────────────────────

/** 黄経 lon がどのハウスに入るかを判定（純粋関数） */
function _whichHouse(lon, cusps12) {
  for (let i = 0; i < 12; i++) {
    const start = cusps12[i];
    const end   = cusps12[(i + 1) % 12];
    const span  = norm360(end - start);
    const dist  = norm360(lon - start);
    if (dist < span) return i + 1;
  }
  return 1;
}

/**
 * Layer C トレース — 全惑星のハウス帰属（全システム）
 */
function _traceLayerC(planetValues, houseValues) {
  const systemNames = ['placidus', 'campanus', 'regiomontanus', 'equal', 'wholeSigns'];

  const cuspArrays = {};
  for (const sys of systemNames) {
    const h = houseValues[sys];
    cuspArrays[sys] = Array.from({ length: 12 }, (_, i) => h[`h${i + 1}`]);
  }

  const result = {};
  for (const [key, pv] of Object.entries(planetValues)) {
    const lon = pv.lon;
    const placement = {};
    for (const sys of systemNames) {
      const cusps = cuspArrays[sys];
      const house = _whichHouse(lon, cusps);
      // 判定に使ったカスプ区間を明示
      const idx = house - 1;
      const start = f6(cusps[idx]);
      const end   = f6(cusps[(idx + 1) % 12]);
      const span  = f6(norm360(end - start));
      const dist  = f6(norm360(lon - start));
      placement[sys] = {
        house,
        formula: `norm360(${f6(lon)} − ${start}) = ${dist} < span(${start}〜${end}) = ${span}`,
        interval: `H${house}: ${start}° 〜 ${end}°`,
      };
    }
    result[key] = { lon_deg: f6(lon), placement };
  }
  return result;
}

// ─────────────────────────────────────────────────────────────────────
// LAYER D — アラビックパーツ・ロット
// ─────────────────────────────────────────────────────────────────────

/** 伝統的支配星を返す（牡羊=火・牡牛=金…の伝統的割り当て） */
function _rulerKey(cuspLon) {
  const sign = Math.floor(norm360(cuspLon) / 30);
  return ['mars','venus','mercury','moon','sun','mercury',
          'venus','mars','jupiter','saturn','saturn','jupiter'][sign];
}

/**
 * Layer D トレース — 昼夜判定 + 全ロット計算
 */
function _traceLayerD(planetValues, anglesValues, houseValues, jdUtc, jdTdb, lat, lon, eps) {
  const { asc, mc } = anglesValues;
  const sun  = planetValues.sun.lon;
  const moon = planetValues.moon.lon;
  const { h2, h7, h8, h9, h12 } = houseValues.placidus;

  // 昼夜判定（太陽の高度角）
  const { ra: sunRa, dec: sunDec } = eclipticToEquatorial(
    planetValues.sun.lon, planetValues.sun.lat, eps,
  );
  const { alt: sunAlt } = altitudeAzimuth(sunRa, sunDec, jdUtc, lat, lon);
  const isDiurnal = sunAlt > 0;

  const dayNightSteps = [
    step(
      '太陽の赤道座標（RA / Dec）',
      '黄道→赤道変換 / 球面三角法',
      'eclipticToEquatorial(sun.lon, sun.lat, ε)',
      { sun_lon: f6(sun), sun_lat: f6(planetValues.sun.lat), eps: f6(eps) },
      { ra_deg: f6(sunRa), dec_deg: f6(sunDec) }, '度',
    ),
    step(
      '太陽の高度角',
      '地平座標変換 / 球面三角法',
      'sin(alt) = sin φ · sin δ + cos φ · cos δ · cos H',
      { ra_deg: f6(sunRa), dec_deg: f6(sunDec), lat_deg: f6(lat), lon_deg: f6(lon) },
      { alt_deg: f6(sunAlt) }, '度',
    ),
    step(
      '昼夜判定',
      '太陽が地平線上 → 昼（diurnal）',
      'sunAlt > 0 → diurnal',
      { sunAlt_deg: f6(sunAlt) },
      { isDiurnal, mode: isDiurnal ? '昼（diurnal）' : '夜（nocturnal）' }, '',
    ),
  ];

  const rulerH9Key  = _rulerKey(h9);
  const rulerH12Key = _rulerKey(h12);
  const rulerAscKey = _rulerKey(asc);

  const lotsDefs = {
    fortune: {
      name: 'フォーチュン（幸運のロット）',
      ref: 'Al-Biruni §484 / Ptolemy "Tetrabiblos" I',
      dayFormula:   'ASC + 月 − 太陽',
      nightFormula: 'ASC + 太陽 − 月',
      inputs: { asc: f6(asc), moon: f6(moon), sun: f6(sun) },
      _dayRaw:   asc + moon - sun,
      _nightRaw: asc + sun  - moon,
    },
    spirit: {
      name: 'スピリット（精神のロット）',
      ref: 'Al-Biruni §485',
      dayFormula:   'ASC + 太陽 − 月',
      nightFormula: 'ASC + 月 − 太陽',
      inputs: { asc: f6(asc), sun: f6(sun), moon: f6(moon) },
      _dayRaw:   asc + sun  - moon,
      _nightRaw: asc + moon - sun,
    },
    love: {
      name: 'ラブ（愛のロット）',
      ref: 'Al-Biruni §487',
      dayFormula:   'ASC + 金星 − 太陽',
      nightFormula: 'ASC + 太陽 − 金星',
      inputs: { asc: f6(asc), venus: f6(planetValues.venus.lon), sun: f6(sun) },
      _dayRaw:   asc + planetValues.venus.lon - sun,
      _nightRaw: asc + sun - planetValues.venus.lon,
    },
    substance: {
      name: 'サブスタンス（富・財産）',
      ref: 'Al-Biruni §488',
      dayFormula:   `ASC + 支配星(ASC=${rulerAscKey}) − 木星`,
      nightFormula: `ASC + 木星 − 支配星(ASC=${rulerAscKey})`,
      inputs: { asc: f6(asc), rulerAsc: f6(planetValues[rulerAscKey]?.lon ?? 0), jupiter: f6(planetValues.jupiter.lon) },
      _dayRaw:   asc + (planetValues[rulerAscKey]?.lon ?? 0) - planetValues.jupiter.lon,
      _nightRaw: asc + planetValues.jupiter.lon - (planetValues[rulerAscKey]?.lon ?? 0),
    },
    father: {
      name: 'ファーザー（父）',
      ref: 'Al-Biruni §489',
      dayFormula:   'ASC + 土星 − 太陽',
      nightFormula: 'ASC + 太陽 − 土星',
      inputs: { asc: f6(asc), saturn: f6(planetValues.saturn.lon), sun: f6(sun) },
      _dayRaw:   asc + planetValues.saturn.lon - sun,
      _nightRaw: asc + sun - planetValues.saturn.lon,
    },
    mother: {
      name: 'マザー（母）',
      ref: 'Al-Biruni §490',
      dayFormula:   'ASC + 月 − 金星',
      nightFormula: 'ASC + 金星 − 月',
      inputs: { asc: f6(asc), moon: f6(moon), venus: f6(planetValues.venus.lon) },
      _dayRaw:   asc + moon - planetValues.venus.lon,
      _nightRaw: asc + planetValues.venus.lon - moon,
    },
    siblings: {
      name: '兄弟',
      ref: 'Al-Biruni §491',
      dayFormula:   'ASC + 木星 − 土星',
      nightFormula: 'ASC + 土星 − 木星',
      inputs: { asc: f6(asc), jupiter: f6(planetValues.jupiter.lon), saturn: f6(planetValues.saturn.lon) },
      _dayRaw:   asc + planetValues.jupiter.lon - planetValues.saturn.lon,
      _nightRaw: asc + planetValues.saturn.lon - planetValues.jupiter.lon,
    },
    children: {
      name: '子供',
      ref: 'Al-Biruni §492',
      dayFormula:   'ASC + 土星 − 木星',
      nightFormula: 'ASC + 木星 − 土星',
      inputs: { asc: f6(asc), saturn: f6(planetValues.saturn.lon), jupiter: f6(planetValues.jupiter.lon) },
      _dayRaw:   asc + planetValues.saturn.lon - planetValues.jupiter.lon,
      _nightRaw: asc + planetValues.jupiter.lon - planetValues.saturn.lon,
    },
    illness: {
      name: '疾病',
      ref: 'Al-Biruni §493',
      dayFormula:   'ASC + 火星 − 土星',
      nightFormula: 'ASC + 土星 − 火星',
      inputs: { asc: f6(asc), mars: f6(planetValues.mars.lon), saturn: f6(planetValues.saturn.lon) },
      _dayRaw:   asc + planetValues.mars.lon - planetValues.saturn.lon,
      _nightRaw: asc + planetValues.saturn.lon - planetValues.mars.lon,
    },
    death: {
      name: '死亡',
      ref: 'Al-Biruni §494',
      dayFormula:   'ASC + H8カスプ − 月',
      nightFormula: 'ASC + 月 − H8カスプ',
      inputs: { asc: f6(asc), h8: f6(h8), moon: f6(moon) },
      _dayRaw:   asc + h8 - moon,
      _nightRaw: asc + moon - h8,
    },
    travel: {
      name: '旅行',
      ref: 'Al-Biruni §495',
      dayFormula:   `ASC + 支配星(H9=${rulerH9Key}) − 土星`,
      nightFormula: `ASC + 土星 − 支配星(H9=${rulerH9Key})`,
      inputs: { asc: f6(asc), rulerH9: f6(planetValues[rulerH9Key]?.lon ?? 0), saturn: f6(planetValues.saturn.lon) },
      _dayRaw:   asc + (planetValues[rulerH9Key]?.lon ?? 0) - planetValues.saturn.lon,
      _nightRaw: asc + planetValues.saturn.lon - (planetValues[rulerH9Key]?.lon ?? 0),
    },
    action: {
      name: '行動（職業）',
      ref: 'Al-Biruni §496',
      dayFormula:   'ASC + 火星 − 太陽',
      nightFormula: 'ASC + 太陽 − 火星',
      inputs: { asc: f6(asc), mars: f6(planetValues.mars.lon), sun: f6(sun) },
      _dayRaw:   asc + planetValues.mars.lon - sun,
      _nightRaw: asc + sun - planetValues.mars.lon,
    },
    marriageMale: {
      name: '婚姻（男性）',
      ref: 'Al-Biruni §497',
      dayFormula:   'ASC + H7カスプ − 金星',
      nightFormula: 'ASC + 金星 − H7カスプ',
      inputs: { asc: f6(asc), h7: f6(h7), venus: f6(planetValues.venus.lon) },
      _dayRaw:   asc + h7 - planetValues.venus.lon,
      _nightRaw: asc + planetValues.venus.lon - h7,
    },
    marriageFemale: {
      name: '婚姻（女性）',
      ref: 'Al-Biruni §498',
      dayFormula:   'ASC + 土星 − 火星',
      nightFormula: 'ASC + 火星 − 土星',
      inputs: { asc: f6(asc), saturn: f6(planetValues.saturn.lon), mars: f6(planetValues.mars.lon) },
      _dayRaw:   asc + planetValues.saturn.lon - planetValues.mars.lon,
      _nightRaw: asc + planetValues.mars.lon - planetValues.saturn.lon,
    },
    enemies: {
      name: '敵対',
      ref: 'Al-Biruni §499',
      dayFormula:   `ASC + 支配星(H12=${rulerH12Key}) − 火星`,
      nightFormula: `ASC + 火星 − 支配星(H12=${rulerH12Key})`,
      inputs: { asc: f6(asc), rulerH12: f6(planetValues[rulerH12Key]?.lon ?? 0), mars: f6(planetValues.mars.lon) },
      _dayRaw:   asc + (planetValues[rulerH12Key]?.lon ?? 0) - planetValues.mars.lon,
      _nightRaw: asc + planetValues.mars.lon - (planetValues[rulerH12Key]?.lon ?? 0),
    },
    blessings: {
      name: '祝福（霊魂）',
      ref: 'Al-Biruni §500',
      dayFormula:   'ASC + 木星 − 土星',
      nightFormula: 'ASC + 土星 − 木星',
      inputs: { asc: f6(asc), jupiter: f6(planetValues.jupiter.lon), saturn: f6(planetValues.saturn.lon) },
      _dayRaw:   asc + planetValues.jupiter.lon - planetValues.saturn.lon,
      _nightRaw: asc + planetValues.saturn.lon - planetValues.jupiter.lon,
    },
  };

  const lots = {};
  for (const [key, def] of Object.entries(lotsDefs)) {
    const rawDay   = norm360(def._dayRaw);
    const rawNight = norm360(def._nightRaw);
    const value    = f6(isDiurnal ? rawDay : rawNight);
    const formula  = isDiurnal ? def.dayFormula : def.nightFormula;
    lots[key] = {
      name: def.name,
      ref:  def.ref,
      mode: isDiurnal ? '昼（diurnal）' : '夜（nocturnal）',
      formula,
      inputs: def.inputs,
      calculation: `norm360(${isDiurnal ? def._dayRaw.toFixed(4) : def._nightRaw.toFixed(4)}) = ${value}°`,
      value_deg: value,
    };
  }

  return {
    dayNight: { steps: dayNightSteps, values: { sunAlt, isDiurnal } },
    lots,
  };
}

// ─────────────────────────────────────────────────────────────────────
// LAYER E — アヤナムシャ
// ─────────────────────────────────────────────────────────────────────

/**
 * Layer E トレース — アヤナムシャ（4 系統）+ サイデリアル変換
 *
 * 歳差量は Lieske et al. 1977（IAU 1976）三次多項式をインラインで展開し、
 * 各中間値を記録する。
 */
function _traceLayerE(planetValues, yearFrac) {
  // ──────────────────────────────────────────────────────────────
  // 歳差量計算（Lieske et al. 1977 / IAU 1976 三次多項式）
  // p_A(T) = 5029.0966″T + 1.0939″T² − 0.0028″T³
  // T = (year − 2000) / 100
  // 歳差累積量 = p_A(T_to) − p_A(T_from=0)
  // ──────────────────────────────────────────────────────────────
  const T_prec    = (yearFrac - 2000) / 100;     // J2000.0 起点のユリウス世紀数
  const T2_prec   = T_prec  * T_prec;
  const T3_prec   = T2_prec * T_prec;
  const pA_c1     = 5029.0966 * T_prec;
  const pA_c2     = 1.0939    * T2_prec;
  const pA_c3     = -0.0028   * T3_prec;
  const pA_arcsec = pA_c1 + pA_c2 + pA_c3;   // p_A(T) − p_A(0) = p_A(T)
  const precDeg   = pA_arcsec / 3600.0;

  const REF_LIESKE = 'Lieske et al. 1977 / IAU 1976 一般歳差三次多項式';

  const precSteps = [
    step('year（小数年）', REF_LIESKE,
      `${parseFloat(yearFrac.toFixed(6))}`, { yearFrac: parseFloat(yearFrac.toFixed(6)) },
      parseFloat(yearFrac.toFixed(6)), '年'),
    step('T = (year − 2000) / 100', REF_LIESKE,
      `(${parseFloat(yearFrac.toFixed(6))} − 2000) / 100 = ${parseFloat(T_prec.toFixed(9))}`,
      { year: parseFloat(yearFrac.toFixed(6)) }, parseFloat(T_prec.toFixed(9)), 'ユリウス世紀'),
    step('T²', REF_LIESKE,
      `${parseFloat(T_prec.toFixed(9))}² = ${parseFloat(T2_prec.toFixed(12))}`,
      { T: parseFloat(T_prec.toFixed(9)) }, parseFloat(T2_prec.toFixed(12)), ''),
    step('T³', REF_LIESKE,
      `${parseFloat(T_prec.toFixed(9))}³ = ${parseFloat(T3_prec.toFixed(14))}`,
      { T: parseFloat(T_prec.toFixed(9)) }, parseFloat(T3_prec.toFixed(14)), ''),
    step('p_A 第1項: 5029.0966″ × T', REF_LIESKE,
      `5029.0966 × ${parseFloat(T_prec.toFixed(9))} = ${parseFloat(pA_c1.toFixed(8))}`,
      { T: parseFloat(T_prec.toFixed(9)) }, parseFloat(pA_c1.toFixed(8)), '″'),
    step('p_A 第2項: 1.0939″ × T²', REF_LIESKE,
      `1.0939 × ${parseFloat(T2_prec.toFixed(12))} = ${parseFloat(pA_c2.toFixed(12))}`,
      { T2: parseFloat(T2_prec.toFixed(12)) }, parseFloat(pA_c2.toFixed(12)), '″'),
    step('p_A 第3項: −0.0028″ × T³', REF_LIESKE,
      `-0.0028 × ${parseFloat(T3_prec.toFixed(14))} = ${parseFloat(pA_c3.toFixed(14))}`,
      { T3: parseFloat(T3_prec.toFixed(14)) }, parseFloat(pA_c3.toFixed(14)), '″'),
    step('p_A（歳差累積量、秒角）', REF_LIESKE,
      `${parseFloat(pA_c1.toFixed(8))} + ${parseFloat(pA_c2.toFixed(12))} + (${parseFloat(pA_c3.toFixed(14))}) = ${parseFloat(pA_arcsec.toFixed(8))}`,
      { c1: parseFloat(pA_c1.toFixed(8)), c2: parseFloat(pA_c2.toFixed(12)), c3: parseFloat(pA_c3.toFixed(14)) },
      parseFloat(pA_arcsec.toFixed(8)), '″'),
    step('precession（度）= p_A / 3600', REF_LIESKE,
      `${parseFloat(pA_arcsec.toFixed(8))} / 3600 = ${parseFloat(precDeg.toFixed(9))}`,
      { pA_arcsec: parseFloat(pA_arcsec.toFixed(8)) }, parseFloat(precDeg.toFixed(9)), '度'),
  ];

  // ──────────────────────────────────────────────────────────────
  // 各アヤナムシャ = J2000.0 基準値 + 歳差累積量
  // ──────────────────────────────────────────────────────────────
  // 基準値（定数）
  const LAHIRI_J2000       = 23.85;        // Calendar Reform Committee 1955
  const RAMAN_J2000        = 23.85 - 0.2;  // = 23.65
  const KRISHNAMURTI_J2000 = 23.85 + 0.7;  // = 24.55
  const FAGAN_BRADLEY_J2000 = 24.042044;   // Fagan "Zodiacs Old and New" 1950

  const lahiriDeg       = LAHIRI_J2000       + precDeg;
  const ramanDeg        = RAMAN_J2000        + precDeg;
  const krishnamurtiDeg = KRISHNAMURTI_J2000 + precDeg;
  const faganBradleyDeg = FAGAN_BRADLEY_J2000 + precDeg;

  const REF_LAHIRI = 'Indian Astronomical Ephemeris / Calendar Reform Committee 1955 / IAU';
  const REF_FAGAN  = 'Fagan "Zodiacs Old and New" 1950 / NCGR';

  const ayanamsha = {
    lahiri: {
      name: 'Lahiri（インド政府公式; Calendar Reform Committee 1955）',
      ref: REF_LAHIRI,
      base_J2000_deg: LAHIRI_J2000,
      formula: `${LAHIRI_J2000}°（J2000.0 基準値）+ ${parseFloat(precDeg.toFixed(9))}°（歳差累積） = ${f6(lahiriDeg)}°`,
      inputs: { base_J2000_deg: LAHIRI_J2000, precession_deg: parseFloat(precDeg.toFixed(9)), year: parseFloat(yearFrac.toFixed(6)) },
      value_deg: f6(lahiriDeg),
    },
    raman: {
      name: 'Raman（B.V. Raman）',
      ref: 'B.V. Raman の著作群',
      base_J2000_deg: RAMAN_J2000,
      formula: `${RAMAN_J2000}°（Lahiri − 0.2°）+ ${parseFloat(precDeg.toFixed(9))}° = ${f6(ramanDeg)}°`,
      inputs: { base_J2000_deg: RAMAN_J2000, precession_deg: parseFloat(precDeg.toFixed(9)) },
      value_deg: f6(ramanDeg),
    },
    krishnamurti: {
      name: 'Krishnamurti（KP システム）',
      ref: 'K.S. Krishnamurti の著作群',
      base_J2000_deg: KRISHNAMURTI_J2000,
      formula: `${KRISHNAMURTI_J2000}°（Lahiri + 0.7°）+ ${parseFloat(precDeg.toFixed(9))}° = ${f6(krishnamurtiDeg)}°`,
      inputs: { base_J2000_deg: KRISHNAMURTI_J2000, precession_deg: parseFloat(precDeg.toFixed(9)) },
      value_deg: f6(krishnamurtiDeg),
    },
    faganBradley: {
      name: 'Fagan-Bradley（バビロニア基準）',
      ref: REF_FAGAN,
      base_J2000_deg: FAGAN_BRADLEY_J2000,
      formula: `${FAGAN_BRADLEY_J2000}°（J2000.0 基準値）+ ${parseFloat(precDeg.toFixed(9))}° = ${f6(faganBradleyDeg)}°`,
      inputs: { base_J2000_deg: FAGAN_BRADLEY_J2000, precession_deg: parseFloat(precDeg.toFixed(9)) },
      value_deg: f6(faganBradleyDeg),
    },
  };

  // サイデリアル変換（Lahiri 使用）
  const sidPlanets = {};
  for (const [key, pv] of Object.entries(planetValues)) {
    const sid = norm360(pv.lon - lahiriDeg);
    sidPlanets[key] = {
      lon_tropical_deg: f6(pv.lon),
      formula: `norm360(${f6(pv.lon)}° − ${f6(lahiriDeg)}°) = ${f6(sid)}°`,
      inputs: { tropical_deg: f6(pv.lon), lahiri_deg: f6(lahiriDeg) },
      lon_sidereal_deg: f6(sid),
    };
  }

  return { precessionSteps: precSteps, ayanamsha, sidPlanets };
}

// ─────────────────────────────────────────────────────────────────────
// LAYER F — プログレッション・ディレクション
// ─────────────────────────────────────────────────────────────────────

/**
 * セカンダリープログレッション（純粋計算部）
 * 定義: 1 日 = 1 年（1 day = 1 year 換算）
 */
function _traceSecondary(bsp, jdTdb, age, earthSsb) {
  const jdProg = jdTdb + age;   // 1年=1日

  const earthSsbP = bsp.computePosition(399, 0, jdProg);
  const sunSsbP   = bsp.computePosition(10,  0, jdProg);
  const DT = 0.5 / 86400;
  const eP = bsp.computePosition(399, 0, jdProg + DT);
  const eM = bsp.computePosition(399, 0, jdProg - DT);
  const earthVelP = {
    vx: (eP[0]-eM[0])/(2*DT),
    vy: (eP[1]-eM[1])/(2*DT),
    vz: (eP[2]-eM[2])/(2*DT),
  };

  const planets = {};
  for (const { naif, name, key } of PLANET_LIST) {
    const p = _tracePlanetPos(bsp, naif, name, jdProg, earthSsbP, sunSsbP, earthVelP);
    planets[key] = { lon_deg: f6(p.values.lon), lat_deg: f6(p.values.lat) };
  }

  return {
    method: 'セカンダリープログレッション（1日=1年）',
    ref: 'Ptolemy "Tetrabiblos" III.10 / Ptolemaic progression',
    formula: 'jdProgressed = jdNatal + age_years  [1日=1年の換算]',
    inputs: { jdNatal: f6(jdTdb), age_years: age },
    jdProgressed: f6(jdProg),
    planets,
  };
}

/**
 * ソーラーアークディレクション（純粋関数）
 * Naibod 速度（≈太陽の平均角速度）から全惑星に均等弧を加算
 */
function _traceSolarArc(natalPlanets, progPlanets) {
  const arc = norm360(progPlanets.sun.lon_deg - natalPlanets.sun.lon);
  const directed = {};
  for (const [key, pv] of Object.entries(natalPlanets)) {
    directed[key] = {
      natal_deg: f6(pv.lon),
      formula:   `norm360(${f6(pv.lon)} + ${f6(arc)})`,
      directed_deg: f6(norm360(pv.lon + arc)),
    };
  }
  return {
    method: 'ソーラーアークディレクション',
    ref: 'Naibod 1557（1°/year ≈ 太陽の平均角速度）',
    formula: 'arc = progressed(☉) − natal(☉)  → 全惑星に均等加算',
    arc_deg: f6(arc),
    directed,
  };
}

/**
 * プライマリーディレクション — 1天体（promissor）から ASC（significator）への弧（純粋関数）
 *
 * Ptolemy "Tetrabiblos" / Gansten "Primary Directions" Ch.3（球面幾何）
 *
 * @param {string} planetName  表示用名称（例: '太陽 ☉'）
 * @param {number} lon         天体の of-date 黄経（度）
 * @param {number} lat         天体の of-date 黄緯（度）
 * @param {number} ascLon      ASC の黄経（度）
 * @param {number} eps         黄道傾斜角 ε（度）
 * @param {number} phi         観測地の地理緯度（度）
 */
function _tracePrimaryDirPlanet(planetName, lon, lat, ascLon, eps, phi) {
  const steps = [];
  const REF_GANSTEN = 'Ptolemy "Tetrabiblos" III.10–14 / Gansten "Primary Directions" (2009) pp.147–150';
  const REF_COORD   = 'Meeus "Astronomical Algorithms" Ch.13 式13.3–13.4';

  // ── 黄道 → 赤道変換（Meeus Ch.13）──────────────────────────────
  // α = atan2(sinλ·cosε − tanβ·sinε, cosλ)
  // δ = arcsin(sinβ·cosε + cosβ·sinε·sinλ)
  const lonR = lon * D2R;
  const latR = lat * D2R;
  const epsR = eps * D2R;
  const sinLon = Math.sin(lonR);
  const cosLon = Math.cos(lonR);
  const sinLat = Math.sin(latR);
  const cosLat = Math.cos(latR);
  const sinEps = Math.sin(epsR);
  const cosEps = Math.cos(epsR);

  const ra_y   =  sinLon * cosEps - (sinLat / cosLat) * sinEps;
  const ra_x   =  cosLon;
  const ra     = norm360(Math.atan2(ra_y, ra_x) * R2D);
  const sinDec =  sinLat * cosEps + cosLat * sinEps * sinLon;
  const dec    =  Math.asin(Math.max(-1, Math.min(1, sinDec))) * R2D;

  steps.push(step(`${planetName}: 黄道→赤道変換 / sin δ = sinβ·cosε + cosβ·sinε·sinλ`,
    REF_COORD,
    `sin δ = ${parseFloat(sinLat.toFixed(9))}×${parseFloat(cosEps.toFixed(9))} + ${parseFloat(cosLat.toFixed(9))}×${parseFloat(sinEps.toFixed(9))}×${parseFloat(sinLon.toFixed(9))} = ${parseFloat(sinDec.toFixed(9))}`,
    { lon, lat, eps }, { ra_deg: f6(ra), dec_deg: f6(dec) }, '度'));

  // ── 出没差 AD = arcsin(tan φ · tan δ) ──────────────────────────
  const tanPhi    = Math.tan(phi * D2R);
  const tanDec    = Math.tan(dec * D2R);
  const tanProduct = tanPhi * tanDec;
  if (Math.abs(tanProduct) > 1) {
    return {
      planet: planetName,
      lon_deg: f6(lon), lat_deg: f6(lat),
      ra_deg: f6(ra), dec_deg: f6(dec),
      error: `周極・没入不能条件 |tan φ · tan δ| = ${parseFloat(Math.abs(tanProduct).toFixed(6))} > 1`,
    };
  }
  const ad = Math.asin(tanProduct) * R2D;
  steps.push(step(`${planetName}: 出没差 AD = arcsin(tan φ · tan δ)`,
    REF_GANSTEN,
    `arcsin(tan(${f6(phi)}°) × tan(${f6(dec)}°)) = arcsin(${parseFloat(tanPhi.toFixed(9))} × ${parseFloat(tanDec.toFixed(9))}) = arcsin(${parseFloat(tanProduct.toFixed(9))}) = ${f6(ad)}°`,
    { phi_deg: f6(phi), dec_deg: f6(dec), tanPhi: parseFloat(tanPhi.toFixed(9)), tanDec: parseFloat(tanDec.toFixed(9)) },
    f6(ad), '度'));

  // ── OA（Oblique Ascension）= RA − AD ────────────────────────────
  const oa = norm360(ra - ad);
  steps.push(step(`${planetName}: OA = RA − AD`,
    REF_GANSTEN,
    `norm360(${f6(ra)} − ${f6(ad)}) = ${f6(oa)}`,
    { ra_deg: f6(ra), ad_deg: f6(ad) }, f6(oa), '度'));

  // ── ASC の OA ───────────────────────────────────────────────────
  const ascLonR  = ascLon * D2R;
  const ra_asc_y = Math.sin(ascLonR) * cosEps;   // β=0 なので tan β = 0
  const ra_asc_x = Math.cos(ascLonR);
  const ra_asc   = norm360(Math.atan2(ra_asc_y, ra_asc_x) * R2D);
  const sinDec_asc = Math.sin(epsR) * Math.sin(ascLonR);  // β=0
  const dec_asc    = Math.asin(Math.max(-1, Math.min(1, sinDec_asc))) * R2D;
  const tanProd_asc = tanPhi * Math.tan(dec_asc * D2R);
  const ad_asc  = Math.abs(tanProd_asc) <= 1 ? Math.asin(tanProd_asc) * R2D : 0;
  const oa_asc  = norm360(ra_asc - ad_asc);
  steps.push(step('ASC: RA, dec, AD, OA',
    REF_GANSTEN,
    `ASC(${f6(ascLon)}°): RA=${f6(ra_asc)}°, dec=${f6(dec_asc)}°, AD=${f6(ad_asc)}°, OA=${f6(oa_asc)}°`,
    { ascLon: f6(ascLon), ra_asc: f6(ra_asc), dec_asc: f6(dec_asc), ad_asc: f6(ad_asc) },
    f6(oa_asc), '度'));

  // ── プライマリーアーク ─────────────────────────────────────────
  const arc = norm360(oa - oa_asc);
  steps.push(step(`プライマリーアーク（${planetName} → ASC）`,
    REF_GANSTEN,
    `norm360(OA(天体) − OA(ASC)) = norm360(${f6(oa)} − ${f6(oa_asc)}) = ${f6(arc)}  ← 年数として解釈（1° = 1年）`,
    { oa_planet: f6(oa), oa_asc: f6(oa_asc) }, f6(arc), '度（≈ 年）'));

  return {
    planet: planetName,
    lon_deg: f6(lon), lat_deg: f6(lat),
    ra_deg: f6(ra), dec_deg: f6(dec),
    ad_deg: f6(ad), oa_deg: f6(oa),
    oa_asc_deg: f6(oa_asc),
    arc_deg: f6(arc),
    steps,
  };
}

/**
 * Layer F 全体トレース
 */
function _traceLayerF(bsp, tsValues, planetValues, anglesValues, lat, age) {
  const { jdTdb } = tsValues;
  const earthSsb = bsp.computePosition(399, 0, jdTdb);

  const secondary = _traceSecondary(bsp, jdTdb, age, earthSsb);
  const solarArc  = _traceSolarArc(planetValues, secondary.planets);

  // プライマリー方向 — 全7惑星
  const primaryDirections = {};
  for (const { name, key } of PLANET_LIST) {
    const pv = planetValues[key];
    primaryDirections[key] = _tracePrimaryDirPlanet(
      name, pv.lon, pv.lat,
      anglesValues.asc, anglesValues.obliquity, lat,
    );
  }

  return { age_years: age, secondary, solarArc, primaryDirections };
}

// ─────────────────────────────────────────────────────────────────────
// メインオーケストレーター
// ─────────────────────────────────────────────────────────────────────

/**
 * 全層計算を実行し、全ステップ・中間値を含む JSON-serializable な結果を返す。
 *
 * JSON 構造:
 *   各計算は { steps, values } の形式を持つ。
 *   steps[] = [ { label, ref, formula, inputs, value, unit }, ... ]
 *   values  = 後続層に渡す最終値オブジェクト
 *
 * @param {object} params   - { utcY, utcMo, utcD, utcHr, utcMn, utcSc,
 *                              lat, lon, locationName }
 * @param {number} [age=30] - プログレッションの進行年数
 * @param {string} [bspUrl] - BSP URL
 * @returns {Promise<object>} JSON-serializable な全層計算トレース結果
 */
export async function calcAll(params, age = 30, bspUrl = './data/catalogs/de440s.bsp') {
  const { utcY, utcMo, utcD, utcHr, utcMn, utcSc, lat, lon, locationName } = params;

  // BSP ロード（唯一の副作用）
  const buf = await loadBsp(bspUrl);
  const bsp = parseBsp(buf);

  // ── Layer A ─────────────────────────────────────────────
  const timescale = _traceTimescale(utcY, utcMo, utcD, utcHr, utcMn, utcSc);
  const layerA    = _traceLayerA(bsp, timescale);

  // 後続層に渡す値を整理
  const tsVals = timescale.values;
  const planetValues = {};
  for (const [k, v] of Object.entries(layerA.planets)) {
    planetValues[k] = v.values;
  }

  // ── Layer B ─────────────────────────────────────────────
  const layerB = _traceLayerB(tsVals.jdUtc, tsVals.jdTdb, lat, lon);
  const anglesValues = layerB.angles.values;
  const houseValues = {};
  for (const [sys, h] of Object.entries(layerB.houses)) {
    houseValues[sys] = h.values;
  }

  // ── Layer C ─────────────────────────────────────────────
  const layerC = _traceLayerC(planetValues, houseValues);

  // ── Layer D ─────────────────────────────────────────────
  const layerD = _traceLayerD(
    planetValues, anglesValues, houseValues,
    tsVals.jdUtc, tsVals.jdTdb, lat, lon, anglesValues.obliquity,
  );

  // ── Layer E ─────────────────────────────────────────────
  const layerE = _traceLayerE(planetValues, tsVals.yearFrac);

  // ── Layer F ─────────────────────────────────────────────
  const layerF = _traceLayerF(bsp, tsVals, planetValues, anglesValues, lat, age);

  // ── 構造化して返す ───────────────────────────────────────
  const pad = n => String(n).padStart(2, '0');
  return {
    meta: {
      generated: new Date().toISOString(),
      engine: 'calc-all.js / Stella-JS (MIT)',
      description: '各 steps[] に formula/inputs/value/ref を格納した全計算トレース JSON。' +
                   'AI による検証・連続性確認を目的とする。',
      params: {
        utc: `${utcY}-${pad(utcMo)}-${pad(utcD)} ${pad(utcHr)}:${pad(utcMn)}:${pad(utcSc)}`,
        lat, lon, locationName: locationName ?? '',
        age_years: age,
      },
    },
    layerA: {
      description: '時刻系変換 → BSP 惑星位置（光行時・光偏差・光行差・of-date 歳差）',
      timescale,
      earthVelocity: layerA.earthVelocity,
      planets: layerA.planets,
    },
    layerB: {
      description: '角度（RAMC/MC/ASC）+ 全ハウスシステム（5系統）',
      ...layerB,
    },
    layerC: {
      description: '全惑星のハウス帰属（5システム横断）— 区間判定式付き',
      placement: layerC,
    },
    layerD: {
      description: '昼夜判定 + アラビックパーツ 15 ロット（Al-Biruni §483–539）',
      ...layerD,
    },
    layerE: {
      description: 'アヤナムシャ 4 系統（Lahiri / Raman / Krishnamurti / Fagan-Bradley）+ サイデリアル変換',
      ...layerE,
    },
    layerF: {
      description: 'セカンダリープログレッション / ソーラーアーク / プライマリーディレクション（全7惑星）',
      ...layerF,
    },
  };
}
