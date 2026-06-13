/**
 * params.js — 計算トレースビューア共通パラメータ（localStorage ブリッジ）
 *
 * 保存形式:
 *   localStorage['calcTraceParams'] = JSON({
 *     jstStr,           // "2026-06-04T00:52" (datetime-local 値)
 *     utcY, utcMo, utcD, utcHr, utcMn, utcSc,  // UTC 分解値（整数）
 *     lat, lon,         // 緯度・経度（float, 度）
 *     locationName,     // 地名表示用文字列
 *   })
 */

const KEY = 'calcTraceParams';

/** デフォルト値（東京 2026-06-04 00:52 JST = UTC 15:52） */
export const DEFAULT = Object.freeze({
  jstStr:       '2026-06-04T00:52',
  utcY: 2026, utcMo: 6, utcD: 4, utcHr: 15, utcMn: 52, utcSc: 0,
  lat: 35.6895, lon: 139.6917,
  locationName: '東京',
});

/** localStorage から読み込む。不正値の場合は null を返す */
export function loadParams() {
  try {
    const raw = localStorage.getItem(KEY);
    if (!raw) return null;
    const p = JSON.parse(raw);
    // 最低限のバリデーション
    if (typeof p.utcY !== 'number' || typeof p.lat !== 'number') return null;
    return p;
  } catch {
    return null;
  }
}

/** localStorage に保存する */
export function saveParams(p) {
  localStorage.setItem(KEY, JSON.stringify(p));
}

/**
 * 現在のパラメータをロードし、なければデフォルト値を返す。
 * 各トレースページで使用する。
 *
 * @returns {{ Y,Mo,D,hr,mn,sc, YEAR,MON,DAY,HR,MIN,SEC, LAT,LON, locationName }}
 */
export function getParams() {
  const p = loadParams() ?? DEFAULT;
  return {
    // 旧スタイル変数名（Y / Mo / D / hr / mn / sc）
    Y:   p.utcY,  Mo: p.utcMo, D:   p.utcD,
    hr:  p.utcHr, mn: p.utcMn, sc:  p.utcSc,
    // 新スタイル変数名（YEAR / MON / DAY / HR / MIN / SEC）
    YEAR: p.utcY, MON: p.utcMo, DAY: p.utcD,
    HR:   p.utcHr, MIN: p.utcMn, SEC: p.utcSc,
    // 共通
    LAT: p.lat, LON: p.lon,
    locationName: p.locationName ?? '',
  };
}

/**
 * JST 文字列（"YYYY-MM-DDTHH:MM"）を UTC 分解値に変換する
 */
export function jstStringToUtc(jstStr) {
  // datetime-local の値は "YYYY-MM-DDTHH:MM"
  const [datePart, timePart] = jstStr.split('T');
  const [Y, Mo, D]  = datePart.split('-').map(Number);
  const [hr, mn]    = timePart.split(':').map(Number);
  // JST = UTC+9 → UTC に変換
  const jst = new Date(Y, Mo - 1, D, hr, mn, 0);
  const utc = new Date(jst.getTime() - 9 * 3600 * 1000);
  return {
    utcY:  utc.getFullYear(),
    utcMo: utc.getMonth() + 1,
    utcD:  utc.getDate(),
    utcHr: utc.getHours(),
    utcMn: utc.getMinutes(),
    utcSc: 0,
  };
}
