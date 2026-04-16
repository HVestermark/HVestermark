'use strict';

/**
 * ramanujan-binary-splitting.js
 *
 * Computes π using Ramanujan's 1914 series accelerated by the
 * binary-splitting algorithm. All rational arithmetic uses JavaScript's
 * native BigInt, so precision is limited only by time and memory.
 *
 * ── Formula ────────────────────────────────────────────────────────────────
 *
 *              2√2      ∞    (4k)! · (1103 + 26390k)
 *   1/π  =  ──────  ·  Σ   ────────────────────────
 *             9801     k=0      (k!)⁴ · 396^{4k}
 *
 * Each term contributes roughly 8 decimal digits of π.
 *
 * ── Binary splitting ───────────────────────────────────────────────────────
 *
 * Write the k-th term as  t(k) = a(k) · ∏_{j=0}^{k} p(j)/q(j)  where
 *
 *   p(0) = q(0) = 1,   a(0) = 1103
 *   p(k) = (4k−3)(4k−2)(4k−1)(4k)    k ≥ 1   [ = (4k)!/(4k−4)! ]
 *   q(k) = k⁴ · 396⁴                 k ≥ 1
 *   a(k) = 1103 + 26390·k
 *
 * split(lo, hi) returns { P, Q, T } with
 *
 *   P  =  ∏_{j=lo}^{hi} p(j)
 *   Q  =  ∏_{j=lo}^{hi} q(j)
 *   T/Q = Σ_{k=lo}^{hi} a(k) · ∏_{j=lo}^{k} p(j)/q(j)
 *
 * Merge rule (m = ⌊(lo+hi)/2⌋):
 *   P(lo,hi) = P(lo,m) · P(m+1,hi)
 *   Q(lo,hi) = Q(lo,m) · Q(m+1,hi)
 *   T(lo,hi) = T(lo,m) · Q(m+1,hi)  +  P(lo,m) · T(m+1,hi)
 *
 * This turns N serial fraction additions into O(log N) levels of
 * big-integer multiplications, giving an asymptotic speedup of
 * roughly N / log²N over naive summation.
 */

// ── Integer square root (floor of √n) ──────────────────────────────────────
// Used once at the end to extract √8 from the squared formula.

function isqrt(n) {
    if (n < 0n) throw new RangeError('isqrt: negative argument');
    if (n < 2n)  return n;

    // Initial estimate guaranteed to be ≥ √n
    const halfBits = BigInt(Math.ceil(n.toString(2).length / 2));
    let x = 1n << halfBits;

    // Newton iterations converge monotonically from above
    let y = (x + n / x) >> 1n;
    while (y < x) {
        x = y;
        y = (x + n / x) >> 1n;
    }
    return x;   // floor(√n)
}

// ── Binary-splitting recursion ──────────────────────────────────────────────

const Q396_4 = 396n ** 4n;   // 24,591,257,856  (constant for all k)

function split(lo, hi) {
    // ── Base case ────────────────────────────────────────────────────────────
    if (lo === hi) {
        const k = BigInt(lo);

        if (lo === 0) {
            // k=0: t(0) = 1103, p(0)=q(0)=1
            return { P: 1n, Q: 1n, T: 1103n };
        }

        // p(k) = (4k-3)(4k-2)(4k-1)(4k)
        const P = (4n*k - 3n) * (4n*k - 2n) * (4n*k - 1n) * (4n*k);
        // q(k) = k^4 * 396^4
        const Q = k ** 4n * Q396_4;
        // T(k,k)/Q(k,k) = a(k) * p(k)/q(k)   ⟹   T = a(k) * P
        const T = (1103n + 26390n * k) * P;
        return { P, Q, T };
    }

    // ── Recursive case ───────────────────────────────────────────────────────
    const m              = Math.floor((lo + hi) / 2);
    const { P: Pl, Q: Ql, T: Tl } = split(lo,   m);
    const { P: Pr, Q: Qr, T: Tr } = split(m + 1, hi);

    return {
        P: Pl * Pr,
        Q: Ql * Qr,
        T: Tl * Qr + Pl * Tr,   // common denominator = Ql*Qr
    };
}

// ── Compute π to `digits` decimal places ────────────────────────────────────

/**
 * @param {number} digits  Decimal digits after the decimal point (default 100)
 * @returns {string}       π as "3.14159…"
 */
function computePi(digits = 100) {
    // ~8 decimal digits per Ramanujan term; add a small safety buffer
    const terms = Math.ceil(digits / 8) + 3;
    const { T, Q } = split(0, terms - 1);

    //  1/π = (√8 / 9801) · (T / Q)
    //  π   = 9801 · Q / (√8 · T)
    //
    // Square to clear the radical:
    //  π²  = 9801² · Q² / (8 · T²)
    //
    // Scale and take integer sqrt:
    //  floor(π · 10^(digits+guard)) = isqrt( 9801² Q² 10^(2d) / (8 T²) )
    //    where d = digits + guard

    const GUARD     = 10;   // extra digits to avoid off-by-one at the last place
    const scale     = 10n ** BigInt(digits + GUARD);
    const piScaled  = isqrt(9801n ** 2n * Q ** 2n * scale ** 2n / (8n * T ** 2n));

    const s = piScaled.toString();   // ≈ π · 10^(digits+GUARD)
    return s[0] + '.' + s.slice(1, digits + 1);
}

// ── Demo ────────────────────────────────────────────────────────────────────

// First 100 decimal places of π (for verification)
const REFERENCE =
    '3.14159265358979323846264338327950288419716939937510' +
    '58209749445923078164062862089986280348253421170679';

console.log('╔══════════════════════════════════════════════════════════╗');
console.log('║  Ramanujan π series · Binary Splitting · JavaScript     ║');
console.log('╚══════════════════════════════════════════════════════════╝\n');

// ── Convergence table ────────────────────────────────────────────────────────
console.log('Convergence (digits gained per term):');
console.log('─'.repeat(62));
console.log('  k   Approximation (first 25 sig. digits)        Correct');
console.log('─'.repeat(62));

for (let n = 1; n <= 6; n++) {
    const { T, Q } = split(0, n - 1);
    const sc = 10n ** 35n;
    const piSc = isqrt(9801n ** 2n * Q ** 2n * sc ** 2n / (8n * T ** 2n));
    const s = piSc.toString();
    const approx = s[0] + '.' + s.slice(1, 25);

    // Count matching digits (stop at first mismatch)
    let correct = 0;
    const ref = REFERENCE.replace('.', '');
    const cmp = approx.replace('.', '');
    while (correct < cmp.length && correct < ref.length && cmp[correct] === ref[correct]) {
        correct++;
    }

    console.log(`  k=${n - 1}  ${approx}  (${correct} digits)`);
}

console.log('─'.repeat(62));
console.log();

// ── Full 100-digit computation ───────────────────────────────────────────────
const DIGITS = 100;
console.log(`Computing π to ${DIGITS} decimal places…\n`);

const t0  = Date.now();
const pi  = computePi(DIGITS);
const ms  = Date.now() - t0;

console.log('Computed : ' + pi);
console.log('Expected : ' + REFERENCE.slice(0, pi.length));

// Count correct characters (includes '3.' prefix)
let matchLen = 0;
for (let i = 0; i < Math.min(pi.length, REFERENCE.length); i++) {
    if (pi[i] !== REFERENCE[i]) break;
    matchLen++;
}
const correctDecimal = matchLen - 2;   // subtract '3.'

console.log(`\n✓  ${correctDecimal} decimal digits correct  (computed in ${ms} ms)\n`);

// ── Export for use as a module ───────────────────────────────────────────────
if (typeof module !== 'undefined') {
    module.exports = { computePi, split, isqrt };
}
