const { LMS, ncdf, ninv, lz, interp, dc, pv, cl, zc } = require('../calculations');

// ---------------------------------------------------------------------------
// ncdf — normal cumulative distribution function
// ---------------------------------------------------------------------------
describe('ncdf', () => {
  it('returns 0.5 at z = 0', () => {
    expect(ncdf(0)).toBeCloseTo(0.5, 5);
  });

  it('matches standard normal table at key z-values', () => {
    expect(ncdf(1.96)).toBeCloseTo(0.975, 3);
    expect(ncdf(-1.96)).toBeCloseTo(0.025, 3);
    expect(ncdf(1.645)).toBeCloseTo(0.95, 2);
    expect(ncdf(2.576)).toBeCloseTo(0.995, 2);
    expect(ncdf(3.0)).toBeCloseTo(0.9987, 3);
  });

  it('is symmetric: ncdf(z) + ncdf(-z) = 1', () => {
    [0.5, 1, 1.5, 2, 2.5, 3].forEach(z => {
      expect(ncdf(z) + ncdf(-z)).toBeCloseTo(1, 8);
    });
  });

  it('is monotonically increasing', () => {
    expect(ncdf(-2)).toBeLessThan(ncdf(-1));
    expect(ncdf(-1)).toBeLessThan(ncdf(0));
    expect(ncdf(0)).toBeLessThan(ncdf(1));
    expect(ncdf(1)).toBeLessThan(ncdf(2));
  });

  it('output is always in (0, 1)', () => {
    [-5, -3, 0, 3, 5].forEach(z => {
      expect(ncdf(z)).toBeGreaterThan(0);
      expect(ncdf(z)).toBeLessThan(1);
    });
  });
});

// ---------------------------------------------------------------------------
// ninv — inverse normal (quantile function)
// ---------------------------------------------------------------------------
describe('ninv', () => {
  it('returns -Infinity for p = 0 and +Infinity for p = 1', () => {
    expect(ninv(0)).toBe(-Infinity);
    expect(ninv(1)).toBe(Infinity);
  });

  it('returns ~0 at p = 0.5 (median)', () => {
    expect(ninv(0.5)).toBeCloseTo(0, 2);
  });

  it('returns correct z for clinically important quantiles', () => {
    expect(ninv(0.975)).toBeCloseTo(1.96, 1);
    expect(ninv(0.025)).toBeCloseTo(-1.96, 1);
    expect(ninv(0.9)).toBeCloseTo(1.282, 1);
    expect(ninv(0.1)).toBeCloseTo(-1.282, 1);
    expect(ninv(0.97)).toBeCloseTo(1.881, 1);  // Fenton 97th-percentile boundary
    expect(ninv(0.03)).toBeCloseTo(-1.881, 1); // Fenton 3rd-percentile boundary
  });

  it('is anti-symmetric: ninv(p) = -ninv(1 - p)', () => {
    [0.1, 0.25, 0.3, 0.4].forEach(p => {
      expect(ninv(p)).toBeCloseTo(-ninv(1 - p), 5);
    });
  });

  it('round-trips with ncdf: ncdf(ninv(p)) ≈ p', () => {
    [0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99].forEach(p => {
      expect(ncdf(ninv(p))).toBeCloseTo(p, 3);
    });
  });
});

// ---------------------------------------------------------------------------
// lz — LMS z-score transform
// ---------------------------------------------------------------------------
describe('lz', () => {
  it('returns 0 when x equals the median M, for any L', () => {
    // Negative L (male weight, late gestation)
    expect(lz(3940, -0.3394, 3940, 0.1331)).toBeCloseTo(0, 10);
    // Positive L (male weight, early gestation)
    expect(lz(1313, 0.1916, 1313, 0.1525)).toBeCloseTo(0, 10);
    // L = 1 (all length data)
    expect(lz(50.82, 1, 50.82, 0.04)).toBeCloseTo(0, 10);
    // L = 0 branch
    expect(lz(500, 0, 500, 0.15)).toBeCloseTo(0, 10);
  });

  it('returns positive z for x > M and negative z for x < M', () => {
    expect(lz(1500, 0.1916, 1313, 0.1525)).toBeGreaterThan(0);
    expect(lz(1000, 0.1916, 1313, 0.1525)).toBeLessThan(0);
  });

  it('uses log formula (L ≈ 0 branch) correctly', () => {
    const M = 1313, S = 0.15;
    // lz(M*exp(S), 0, M, S) = ln(exp(S))/S = 1
    expect(lz(M * Math.exp(S), 0, M, S)).toBeCloseTo(1, 8);
    // lz(M*exp(-S), 0, M, S) = -1
    expect(lz(M * Math.exp(-S), 0, M, S)).toBeCloseTo(-1, 8);
  });

  it('uses power formula correctly for L = 1 (all length data)', () => {
    // For L=1: lz(M*(1+S), 1, M, S) = ((1+S) - 1)/S = 1
    const M = 50.82, S = 0.04;
    expect(lz(M * (1 + S), 1, M, S)).toBeCloseTo(1, 8);
    expect(lz(M * (1 - S), 1, M, S)).toBeCloseTo(-1, 8);
  });

  it('gives z ≈ ±1.282 at the 10th/90th percentile measurement', () => {
    // pv gives the measurement at a percentile; lz should recover the corresponding z
    const [L, M, S] = [0.1916, 1313, 0.1525];
    expect(lz(pv(10, L, M, S), L, M, S)).toBeCloseTo(ninv(0.1), 3);
    expect(lz(pv(90, L, M, S), L, M, S)).toBeCloseTo(ninv(0.9), 3);
  });
});

// ---------------------------------------------------------------------------
// interp — LMS table linear interpolation
// ---------------------------------------------------------------------------
describe('interp', () => {
  const mw = LMS.male.weight;

  it('returns exact row values for integer weeks', () => {
    const row28 = mw.find(r => r[0] === 28);
    const result = interp(mw, 28);
    expect(result[0]).toBe(row28[1]); // L
    expect(result[1]).toBe(row28[2]); // M
    expect(result[2]).toBe(row28[3]); // S
  });

  it('returns exact values at the lower boundary (week 22)', () => {
    const row22 = mw.find(r => r[0] === 22);
    expect(interp(mw, 22)[1]).toBe(row22[2]); // M = 522
  });

  it('returns exact values at the upper boundary (week 50)', () => {
    const row50 = mw.find(r => r[0] === 50);
    expect(interp(mw, 50)[1]).toBe(row50[2]); // M = 4618
  });

  it('interpolates linearly at a fractional week (28.5)', () => {
    // Week 28: M=1313, Week 29: M=1533 → midpoint M=(1313+1533)/2=1423
    const [, M] = interp(mw, 28.5);
    expect(M).toBeCloseTo((1313 + 1533) / 2, 5);
  });

  it('interpolates all three LMS parameters, not just M', () => {
    // Week 28: L=0.1916, Week 29: L=0.1619 → midpoint L=0.17675
    const [L] = interp(mw, 28.5);
    expect(L).toBeCloseTo((0.1916 + 0.1619) / 2, 5);
  });

  it('returns null for gestational weeks below the table range', () => {
    expect(interp(mw, 21)).toBeNull();
    expect(interp(mw, 0)).toBeNull();
  });

  it('works for all three metrics and both sexes', () => {
    expect(interp(LMS.female.weight, 30)).not.toBeNull();
    expect(interp(LMS.male.length,   30)).not.toBeNull();
    expect(interp(LMS.female.hc,     30)).not.toBeNull();
  });
});

// ---------------------------------------------------------------------------
// dc — full percentile/z-score calculation
// ---------------------------------------------------------------------------
describe('dc', () => {
  it('gives pct ≈ 50 and z ≈ 0 at the median weight (male, 40 wks)', () => {
    const r = dc(3940, 'male', 'weight', 40);
    expect(r.pct).toBeCloseTo(50, 0);
    expect(r.z).toBeCloseTo(0, 1);
  });

  it('gives pct ≈ 50 at the median weight (female, 40 wks)', () => {
    const r = dc(3668, 'female', 'weight', 40);
    expect(r.pct).toBeCloseTo(50, 0);
    expect(r.z).toBeCloseTo(0, 1);
  });

  it('gives pct ≈ 50 for median length and HC', () => {
    // Male, 40 wks: length M = 50.82 cm, HC M = 35.26 cm
    expect(dc(50.82, 'male', 'length', 40).pct).toBeCloseTo(50, 0);
    expect(dc(35.26, 'male', 'hc',     40).pct).toBeCloseTo(50, 0);
  });

  it('gives pct ≈ 50 at median for female length and HC', () => {
    // Female, 40 wks: length M = 50.14 cm, HC M = 34.66 cm
    expect(dc(50.14, 'female', 'length', 40).pct).toBeCloseTo(50, 0);
    expect(dc(34.66, 'female', 'hc',     40).pct).toBeCloseTo(50, 0);
  });

  it('gives negative z and SGA-range pct for a small-for-gestational-age weight', () => {
    // 1000 g at 28 wks male (median is 1313 g) → well below median, should be SGA
    const r = dc(1000, 'male', 'weight', 28);
    expect(r.z).toBeLessThan(0);
    expect(r.pct).toBeLessThan(10);
  });

  it('gives positive z for an above-median measurement', () => {
    // 1700 g at 28 wks male (median 1313 g)
    const r = dc(1700, 'male', 'weight', 28);
    expect(r.z).toBeGreaterThan(0);
    expect(r.pct).toBeGreaterThan(50);
  });

  it('returns null for gestational weeks outside the valid range', () => {
    expect(dc(1313, 'male', 'weight', 21)).toBeNull();
    expect(dc(500,  'male', 'weight', 10)).toBeNull();
  });

  it('shows correct sex difference: same weight ranks higher for females', () => {
    // At 30 wks: male median = 1787 g, female median = 1707 g
    // 1750 g is above the female median but below the male median
    const male   = dc(1750, 'male',   'weight', 30);
    const female = dc(1750, 'female', 'weight', 30);
    expect(female.pct).toBeGreaterThan(male.pct);
  });

  it('returns the LMS median in the result object', () => {
    const r = dc(1787, 'male', 'weight', 30);
    expect(r.M).toBeCloseTo(1787, 0); // M at 30 wks = 1787 g
  });

  it('returns z rounded to 2 decimal places and pct to 1 decimal place', () => {
    const r = dc(1400, 'male', 'weight', 28);
    expect(r.z.toString()).toMatch(/^-?\d+\.\d{1,2}$/);
    expect(r.pct.toString()).toMatch(/^\d+\.?\d*$/);
  });

  it('handles fractional weeks (28 + 3 days = 28 + 3/7 weeks)', () => {
    const wks = 28 + 3 / 7;
    const r = dc(1313, 'male', 'weight', wks);
    // 1313 g is the exact median at 28 wks; at 28+3/7 wks the median is higher,
    // so 1313 g should be slightly below median (pct < 50)
    expect(r).not.toBeNull();
    expect(r.pct).toBeLessThan(50);
  });
});

// ---------------------------------------------------------------------------
// pv — percentile to measurement value
// ---------------------------------------------------------------------------
describe('pv', () => {
  it('returns M at the 50th percentile (ninv(0.5) ≈ 0)', () => {
    // pv(50, L, M, S): ninv(0.5)≈0 → M*(1+L*S*0)^(1/L) = M
    expect(pv(50, 0.1916, 1313, 0.1525)).toBeCloseTo(1313, 0);
    expect(pv(50, -0.3394, 3940, 0.1331)).toBeCloseTo(3940, 0);
  });

  it('round-trips with dc at the 10th percentile', () => {
    const [L, M, S] = [0.1916, 1313, 0.1525];
    const val = pv(10, L, M, S);
    expect(dc(val, 'male', 'weight', 28).pct).toBeCloseTo(10, 0);
  });

  it('round-trips with dc at the 90th percentile', () => {
    const [L, M, S] = [0.1916, 1313, 0.1525];
    const val = pv(90, L, M, S);
    expect(dc(val, 'male', 'weight', 28).pct).toBeCloseTo(90, 0);
  });

  it('round-trips with dc at the 3rd and 97th percentiles', () => {
    const [L, M, S] = [-0.3394, 3940, 0.1331];
    expect(dc(pv(3,  L, M, S), 'male', 'weight', 40).pct).toBeCloseTo(3,  0);
    expect(dc(pv(97, L, M, S), 'male', 'weight', 40).pct).toBeCloseTo(97, 0);
  });

  it('returns monotonically increasing values for increasing percentiles', () => {
    const [L, M, S] = [0.1916, 1313, 0.1525];
    expect(pv(3,  L, M, S)).toBeLessThan(pv(10, L, M, S));
    expect(pv(10, L, M, S)).toBeLessThan(pv(50, L, M, S));
    expect(pv(50, L, M, S)).toBeLessThan(pv(90, L, M, S));
    expect(pv(90, L, M, S)).toBeLessThan(pv(97, L, M, S));
  });

  it('works correctly for L = 1 (length data)', () => {
    // Male length at 40 wks: L=1, M=50.82, S=0.04
    expect(pv(50, 1, 50.82, 0.04)).toBeCloseTo(50.82, 1);
    const val10 = pv(10, 1, 50.82, 0.04);
    expect(val10).toBeLessThan(50.82);
    expect(dc(val10, 'male', 'length', 40).pct).toBeCloseTo(10, 0);
  });
});

// ---------------------------------------------------------------------------
// cl — growth classification
// ---------------------------------------------------------------------------
describe('cl', () => {
  it('classifies null as N/A', () => {
    expect(cl(null).lbl).toBe('N/A');
    expect(cl(null).c).toBe('cna');
  });

  it('classifies below 3rd percentile as Extremely SGA', () => {
    expect(cl(0).lbl).toContain('Extremely SGA');
    expect(cl(2.9).lbl).toContain('Extremely SGA');
    expect(cl(0).c).toBe('csga');
  });

  it('classifies 3rd–<10th percentile as SGA (not Extremely)', () => {
    expect(cl(3).lbl).toContain('SGA');
    expect(cl(3).lbl).not.toContain('Extremely');
    expect(cl(9.9).lbl).toContain('SGA');
    expect(cl(9.9).lbl).not.toContain('Extremely');
    expect(cl(3).c).toBe('csga');
  });

  it('classifies 10th–90th percentile as AGA', () => {
    expect(cl(10).lbl).toContain('AGA');
    expect(cl(50).lbl).toContain('AGA');
    expect(cl(90).lbl).toContain('AGA'); // boundary: 90 > 90 is false → AGA
    expect(cl(10).c).toBe('caga');
  });

  it('classifies >90th–97th percentile as LGA (not Extremely)', () => {
    expect(cl(90.1).lbl).toContain('LGA');
    expect(cl(90.1).lbl).not.toContain('Extremely');
    // exactly 97: pct > 97 is false but pct > 90 is true → LGA (not Extremely LGA)
    expect(cl(97).lbl).toContain('LGA');
    expect(cl(97).lbl).not.toContain('Extremely');
    expect(cl(90.1).c).toBe('clga');
  });

  it('classifies above 97th percentile as Extremely LGA', () => {
    expect(cl(97.1).lbl).toContain('Extremely LGA');
    expect(cl(100).lbl).toContain('Extremely LGA');
    expect(cl(97.1).c).toBe('clga');
  });
});

// ---------------------------------------------------------------------------
// zc — z-score colour classification
// ---------------------------------------------------------------------------
describe('zc', () => {
  it('returns zn2 for z < -2', () => {
    expect(zc(-3)).toBe('zn2');
    expect(zc(-2.1)).toBe('zn2');
  });

  it('returns zn1 for -2 ≤ z < -1 (boundary: -2 < -2 is false)', () => {
    expect(zc(-2)).toBe('zn1');
    expect(zc(-1.5)).toBe('zn1');
  });

  it('returns zok for -1 ≤ z ≤ 1', () => {
    expect(zc(-1)).toBe('zok'); // -1 < -1 is false
    expect(zc(0)).toBe('zok');
    expect(zc(1)).toBe('zok');  // 1 > 1 is false
  });

  it('returns zp1 for 1 < z ≤ 2 (boundary: 2 > 2 is false)', () => {
    expect(zc(1.5)).toBe('zp1');
    expect(zc(2)).toBe('zp1');
  });

  it('returns zp2 for z > 2', () => {
    expect(zc(2.1)).toBe('zp2');
    expect(zc(3)).toBe('zp2');
  });
});

// ---------------------------------------------------------------------------
// Clinical reference validation (integration tests)
// ---------------------------------------------------------------------------
describe('Clinical reference validation', () => {
  it('median male weights match Fenton 2013 LMS M-values at key gestational ages', () => {
    // Each M value IS the mathematical median → dc at x=M must give pct≈50
    [[22, 522], [28, 1313], [32, 2390], [36, 3672], [40, 3940]].forEach(([wks, median]) => {
      expect(dc(median, 'male', 'weight', wks).pct).toBeCloseTo(50, 0);
    });
  });

  it('median female weights match Fenton 2013 LMS M-values at key gestational ages', () => {
    [[22, 501], [28, 1259], [32, 2264], [36, 3395], [40, 3668]].forEach(([wks, median]) => {
      expect(dc(median, 'female', 'weight', wks).pct).toBeCloseTo(50, 0);
    });
  });

  it('male median weights are higher than female at every gestational age', () => {
    LMS.male.weight.forEach(([wk, , maleM]) => {
      const femaleRow = LMS.female.weight.find(r => r[0] === wk);
      expect(maleM).toBeGreaterThanOrEqual(femaleRow[2]);
    });
  });

  it('classifies a 1000 g male at 28 wks as SGA', () => {
    const r = dc(1000, 'male', 'weight', 28);
    expect(r.pct).toBeLessThan(10);
    expect(cl(r.pct).c).toBe('csga');
  });

  it('classifies a near-term male at median weight as AGA', () => {
    const r = dc(3672, 'male', 'weight', 36); // median at 36 wks
    expect(cl(r.pct).c).toBe('caga');
  });

  it('pv produces monotonically increasing weight percentile thresholds at every gestational age', () => {
    LMS.male.weight.forEach(([, L, M, S]) => {
      const [p3, p10, p50, p90, p97] = [3, 10, 50, 90, 97].map(p => pv(p, L, M, S));
      expect(p3).toBeLessThan(p10);
      expect(p10).toBeLessThan(p50);
      expect(p50).toBeLessThan(p90);
      expect(p90).toBeLessThan(p97);
    });
  });

  it('all reference table percentile values are positive weights', () => {
    LMS.male.weight.concat(LMS.female.weight).forEach(([, L, M, S]) => {
      [3, 10, 50, 90, 97].forEach(p => {
        expect(pv(p, L, M, S)).toBeGreaterThan(0);
      });
    });
  });
});
