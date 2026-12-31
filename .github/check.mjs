import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { closeSync, openSync, readFileSync, readdirSync, statSync, unlinkSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const read = path => readFileSync(path, 'utf8').replace(/\r\n/g, '\n');
const title = 'Trace information and Wasserstein transport in growing rank';
const author = 'omoriray';
const pages = 23;
const version = '2.1.0';
const date = '2026-12-31';
const editions = ['main', 'tlms-submission'];
const diagnostics = /(?:warning|error)(?:\s*\([^)]*\))?:|(?:LaTeX|Class \S+|Package \S+) Warning|Overfull|Underfull|Missing character:|undefined (?:citations|references)|duplicate destination|^!/im;

function inspect(path) {
  if (statSync(path).isDirectory()) {
    for (const name of readdirSync(path)) {
      if (!['.git', 'fontconfig-cache', '__pycache__'].includes(name)) inspect(join(path, name));
    }
  } else if (/\.(md|tex|py|mjs|json|cff|conf)$|LICENSE$|\.gitignore$/i.test(path)) {
    const bytes = readFileSync(path);
    assert.equal(bytes.findIndex(b => b === 0 || b > 127), -1, 'Invalid ASCII in ' + path);
  }
}
inspect('.');
const sources = editions.map(name => readFileSync('paper/' + name + '.tex'));
assert.ok(sources[0].equals(sources[1]), 'TeX editions differ');
const main = read('paper/main.tex');
const keys = regex => [...main.matchAll(regex)].flatMap(m => m[1].split(','));
assert.deepEqual(keys(/\\author\{([^}]+)\}/g), [author]);
assert.ok(main.includes('pdfauthor={' + author + '}'));
assert.ok(main.includes('pdftitle={' + title + '}'));
assert.ok(main.includes(']{' + title + '}\n\\author'));
assert.ok(main.includes('\\date{December 31, 2026 (v' + version + ')}'));
assert.ok(main.includes('hypertexnames=false'));
assert.ok(main.includes('Methodology and AI Assistance Disclosure'));
assert.doesNotMatch(main, /verify[_\\]+certificates|scripts\/|\.github\/|\.mjs\b|\.py\b/);
const labels = keys(/\\label\{([^}]+)\}/g);
const bib = keys(/\\bibitem\{([^}]+)\}/g);
for (const list of [labels, bib]) assert.equal(list.length, new Set(list).size);
for (const key of keys(/\\(?:eqref|ref)\{([^}]+)\}/g)) assert.ok(labels.includes(key), key);
const cited = keys(/\\cite(?:\[[^\]]*\])?\{([^}]+)\}/g);
assert.deepEqual(new Set(cited), new Set(bib));
for (const key of ['DS', 'Jo', 'MM', 'OV', 'BC', 'KS', 'Ka', 'Bo', 'Gr', 'EMO', 'GP', 'Ku', 'Ru', 'Bu', 'FH', 'La', 'Mi', 'LRR']) {
  assert.ok(bib.includes(key), key);
}
assert.deepEqual(keys(/\\begin\{theorem\}\[[^\]]+\]\\label\{(\w+)\}/g), [...'ABCEF']);
assert.deepEqual(keys(/\\begin\{proposition\}\[[^\]]+\]\\label\{(\w+)\}/g), ['D']);
const compact = main.replace(/\s/g, '');
for (const formula of [
  '\\WW_p\\asymp\\max\\{h,B_p,E_p\\}',
  'p_*(\\gamma)=\\frac{3(1+\\gamma)}{2\\gamma}',
  'b_\\alpha=(a/r^\\alpha)^{1/(\\alpha+1)}', 'p_c=1+1/\\alpha',
  '\\epsilon=1/(2(1+2/\\alpha))', '\\xi+\\epsilonp\\le-1/2',
  'ar^{-2/3}(1+\\logR)^{2/3}', '(s/d)^{1/p}',
  '(a/r^2)^{1/(3+\\beta)}', '\\sqrt2(1-d^{-1/2})',
  '-\\DeltaZ=(D/d)Z', '\\Phi(t)\\le\\exp(t^2/(2D))',
  '\\sqrt2\\exp(p/(8D))', 'p=o(D)',
  '\\U(n)&n^2&n/2&n',
  '\\SU(n)&n^2-1&n/2&(n^2-1)/n',
  '\\SO(d)&d(d-1)/2&(d-2)/4&(d-1)/2',
  '\\Sp(2r)&r(2r+1)&(r+1)/2&(2r+1)/2',
  'N_{\\rmtr}(n,M,0)=\\lceil(M+1)/n\\rceil',
  'N_{\\rmtr}(n,M,0)\\ge\\lceil(M+1)/n\\rceil', '\\lceil2^{15}M/n\\rceil', 'N_{\\rmtr}(2,M,0)\\asympM^3',
  '\\frac{m\\sum_{k=1}^{J}1/k+n\\sum_{k>J}1/k^2}{2\\pi^2n^2}',
  'M^{-(D+k)/2}', '\\eta\\sqrt{JC_nl^{-D}}',
  'N_+&\\asymp_{n,b}M^k', 'N_\\chi&\\asymp_{n,a,b}M^k',
  'aM^{-k/2}\\le\\eta\\lebM^{-k/2}', '(M^{-k}+\\eta^2)^{-1}',
  'A_\\deltaP_a=\\frac1{|O(a)|}\\sum_{b\\inO(a)}A_{\\delta+b}',
  'M^{-(D+k-1)/2}', 'H(F^2)=lH(Ff)', '\\fracQN\\xi(F^2)',
  'M^{-2(D-1)}+M^{1-A}\\eta^2', '\\sqrt{s\\log(2+m/s)}',
  'p_j\\lesssim_n2^{-(2+1/r)j}', '2^j\\sqrt{p_j\\log(2+1/p_j)}',
  '\\frac{(c_nl^{-D}-e_M)_+}{(C_nl^{-D}+e_M)^2}',
  '8\\cdot256^kn!\\,(nL/4)^AL^k',
  '-q^{-k/2}S_k(f)', 'A_0=\\sqrtq/(n(q-1))',
  '\\frac{1}{32\\piqg}\\leW_p(\\mu_{g,q},\\nu_g)\\leC/g',
  'P_0\\ge\\frac{q-2}{q(q-1)}\\ge\\frac1{2q}',
  '\\sum_{k=1}^g\\frac{\\eta_k}{k}', 'l=\\lfloorg/4\\rfloor',
  '\\frac{k-j}{k}\\binom{n-1}j\\binom{k+n-j-1}{n-1}',
  'W_\\infty(\\mu_\\lambda,\\nu)\\lesssim_nq^{-1/(2n)}',
  'X=q^{1/(2n)}\\ge32', 'W_\\infty(\\mu_\\lambda,\\nu)\\lesssim1/(nX)',
]) assert.ok(compact.includes(formula), 'Review changed formula ' + formula);

const zen = JSON.parse(read('.zenodo.json'));
assert.deepEqual(zen.creators, [{ name: author }]);
assert.deepEqual([zen.title, zen.version, zen.publication_date, zen.license, zen.publication_type],
                 [title, version, date, 'MIT', 'preprint']);
const cff = read('CITATION.cff');
for (const line of ['cff-version: 1.2.0', 'title: "' + title + '"', 'version: "' + version + '"',
  'date-released: "' + date + '"', 'license: MIT', 'preferred-citation:']) {
  assert.ok(cff.split('\n').includes(line), line);
}
assert.deepEqual([...cff.matchAll(/- name: "([^"]+)"/g)].map(m => m[1]), [author, author]);
assert.ok(read('LICENSE').startsWith('MIT License\n\nCopyright (c) 2026 ' + author));
const readme = read('README.md');
assert.ok(cff.includes('Preprint, version ' + version + '.'));
assert.ok(readme.includes('Preprint v' + version + ', December 31, 2026.'));
assert.ok(readme.includes('An independent cross-account AI review of the v2.1.0 changes found no\nunresolved major issues. This AI review does not constitute peer review.'));
assert.ok(read('scripts/verify_certificates.py').includes('v' + version + ' (' + date + ')'));
assert.ok(readme.startsWith('# ' + title));
assert.ok(readme.includes(pages + ' pages each'));
console.log('PASS ASCII, source sync, citations and metadata');

function run(command, args, file) {
  const fd = openSync(file, 'w');
  let result;
  try {
    result = spawnSync(command, args, { stdio: ['ignore', fd, fd], windowsHide: true });
  } finally {
    closeSync(fd);
  }
  if (result.error) throw result.error;
  const output = read(file);
  assert.equal(result.status, 0, output);
  assert.doesNotMatch(output, diagnostics);
  return output;
}
const checks = run('python', ['scripts/verify_certificates.py'], 'paper/certificates.log');
const summary = checks.match(/^PASS (\d+ checks including \d+ rejected mutations)$/m);
assert.ok(summary && readme.includes(summary[1]), checks);
const hooks = checks.match(/^hook Weyl dimension: (\d+)$/m);
assert.ok(hooks && Number(hooks[1]) > 2000 && readme.includes(hooks[1] + ' hook'));
for (const section of ['shifted alternants', 'positive grid aliases', 'Fejer energy',
  'Fourier energy upper', 'central slice', 'scalar square Parseval', 'twisted Parseval',
  'weighted determinant diagonal', 'twist energy exponent',
  'shell omitted tail', 'nonzero chord frequency', 'rectangular signs', 'halving telescope']) {
  assert.match(checks, new RegExp('^' + section + ': [1-9]\\d*$', 'm'));
}
console.log(summary[0]);
process.env.SOURCE_DATE_EPOCH = String(Date.parse(date + 'T00:00:00Z') / 1000);
const config = process.platform === 'win32' && resolve('paper', 'fonts-' + process.pid + '.conf');
if (config) {
  writeFileSync(config, '<fontconfig><dir>C:/Windows/Fonts</dir>' +
    '<cachedir>fontconfig-cache</cachedir></fontconfig>\n', { flag: 'wx' });
  process.env.FONTCONFIG_FILE = config;
}
try {
  for (const edition of editions) {
    const base = 'paper/' + edition;
    run('tectonic', ['--only-cached', '--keep-logs', base + '.tex'], base + '.build.log');
    const log = read(base + '.log');
    assert.doesNotMatch(log, diagnostics);
    assert.ok(log.includes('Output written on ' + edition + '.xdv (' + pages + ' pages,'));
    const pdf = readFileSync(base + '.pdf');
    assert.equal(pdf.subarray(0, 5).toString(), '%PDF-');
    assert.ok(pdf.subarray(-64).includes('%%EOF'));
    console.log('PASS ' + base + '.pdf, ' + pages + ' pages, clean Tectonic build');
  }
} finally {
  if (config) unlinkSync(config);
}
console.log('PASS all checks');
