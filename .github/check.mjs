import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { closeSync, openSync, readFileSync, readdirSync, statSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const read = path => readFileSync(path, 'utf8').replace(/\r\n/g, '\n');
const title = 'Trace information and Wasserstein transport in growing rank';
const author = 'omoriray';
const pages = 21;
const version = '1.0.0';
const date = '2026-12-29';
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
assert.ok(main.includes('\\date{December 29, 2026 (v' + version + ')}'));
assert.ok(main.includes('hypertexnames=false'));
assert.ok(main.includes('Methodology and AI Assistance Disclosure'));
assert.doesNotMatch(main, /verify[_\\]+certificates|scripts\/|\.github\/|\.mjs\b|\.py\b/);
const labels = keys(/\\label\{([^}]+)\}/g);
const bib = keys(/\\bibitem\{([^}]+)\}/g);
for (const list of [labels, bib]) assert.equal(list.length, new Set(list).size);
for (const key of keys(/\\(?:eqref|ref)\{([^}]+)\}/g)) assert.ok(labels.includes(key), key);
const cited = keys(/\\cite(?:\[[^\]]*\])?\{([^}]+)\}/g);
assert.deepEqual(new Set(cited), new Set(bib));
for (const key of ['DS', 'Jo', 'MM', 'OV', 'BC', 'KS', 'Ka', 'Bo', 'Gr', 'EMO', 'GP', 'Ku', 'Ru']) {
  assert.ok(bib.includes(key), key);
}
assert.deepEqual(keys(/\\begin\{theorem\}\[[^\]]+\]\\label\{(\w+)\}/g), [...'ABCDE']);
const compact = main.replace(/\s/g, '');
for (const formula of [
  '2^{-60}\\max\\{h,B_p,E_p\\}', '2^{150}(h+B_p+E_p)',
  'ar^{-2/3}(1+\\logR)^{2/3}', '(s/d)^{1/p}',
  '(a/r^2)^{1/(3+\\beta)}', '\\sqrt2(1-d^{-1/2})',
  '\\U(n)&n^2&n/2&n',
  '\\SU(n)&n^2-1&n/2&(n^2-1)/n',
  '\\SO(d)&d(d-1)/2&(d-2)/4&(d-1)/2',
  '\\Sp(2r)&r(2r+1)&(r+1)/2&(2r+1)/2',
  'N_{\\rmtr}(n,M,0)=\\lceil(M+1)/n\\rceil',
  'N_{\\rmtr}(n,M,0)\\le\\lceil2^{15}M/n\\rceil', 'N_{\\rmtr}(2,M,0)\\asympM^3',
  '\\frac{m\\sum_{k=1}^{J}1/k+n\\sum_{k>J}1/k^2}{2\\pi^2n^2}',
  '\\frac{(c_nl^{-D}-\\eta)_+}{(C_nl^{-D}+\\eta)^2}',
  '8\\cdot256^kn!\\,(nL/4)^AL^k',
  '-q^{-k/2}S_k(f)', 'A_0=\\sqrtq/(n(q-1))', 'n^{M-2}\\sqrtq/(q-1)',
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
console.log(summary[0]);
if (process.platform === 'win32') process.env.FONTCONFIG_FILE = resolve('paper/fonts.conf');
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
console.log('PASS all checks');
