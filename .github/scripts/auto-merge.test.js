const assert = require('node:assert')
const { test } = require('node:test')
const { blockingReason, run } = require('./auto-merge.js')

const status = (context, provider, state = 'success') => ({ context, state, description: `provider=${provider} model=x` })
const passedCi = { name: 'ci', conclusion: 'success', app: { slug: 'github-actions' } }

function example({ pr = {}, ...rest } = {}) {
  return {
    pr: {
      number: 1, draft: false, base: { ref: 'main' }, user: { login: 'bot' }, labels: [],
      head: { sha: 'abc', repo: { full_name: 'o/r' } }, ...pr,
    },
    files: [{ filename: 'src/renewcast/delays.py' }],
    statuses: [status('review/independent', 'anthropic')],
    checkRuns: [passedCi],
    authors: ['bot'],
    repo: 'o/r',
    ...rest,
  }
}
const labels = (...names) => names.map((name) => ({ name }))

test('merges a reviewed routine change', () => assert.equal(blockingReason(example()), null))

const blocked = {
  draft: { pr: { draft: true } },
  'other base': { pr: { base: { ref: 'dev' } } },
  fork: { pr: { head: { sha: 'abc', repo: { full_name: 'x/r' } } } },
  'deleted fork': { pr: { head: { sha: 'abc', repo: null } } },
  'unknown author': { pr: { user: { login: 'stranger' } } },
  'hold label': { pr: { labels: labels('hold') } },
  'workflow change': { files: [{ filename: '.github/workflows/ci.yml' }] },
  'file moved out of .github': { files: [{ filename: 'x.yml', previous_filename: '.github/workflows/ci.yml' }] },
  'no CI': { checkRuns: [] },
  'failed CI': { checkRuns: [{ ...passedCi, conclusion: 'failure' }] },
  'CI still running': { checkRuns: [{ ...passedCi, conclusion: null }] },
  'CI result from another app': { checkRuns: [{ ...passedCi, app: { slug: 'other' } }] },
  'no review': { statuses: [] },
  'failed review': { statuses: [status('review/independent', 'anthropic', 'failure')] },
  'review without provider': { statuses: [{ context: 'review/independent', state: 'success', description: null }] },
  'math label with one review': { pr: { labels: labels('math') } },
  'specification with one review': { files: [{ filename: 'docs/specs/poisson.md' }] },
  'math reviewed twice by one provider': {
    pr: { labels: labels('math') },
    statuses: [status('review/independent', 'openai'), status('review/second', 'OpenAI')],
  },
}
for (const [name, change] of Object.entries(blocked)) {
  test(`blocks: ${name}`, () => assert.equal(typeof blockingReason(example(change)), 'string'))
}

test('merges math reviewed by two providers', () => {
  const statuses = [status('review/independent', 'anthropic'), status('review/second', 'openai')]
  assert.equal(blockingReason(example({ pr: { labels: labels('math') }, statuses })), null)
})

test('run merges the reviewed commit, then starts CI on main', async () => {
  const calls = []
  const ok = example()
  const held = example({ pr: { number: 2, labels: labels('hold') } })
  const rest = {
    pulls: { list: 'list', listFiles: 'files', merge: async (a) => calls.push(['merge', a.pull_number, a.sha]) },
    repos: { getCombinedStatusForRef: async () => ({ data: { statuses: ok.statuses } }) },
    checks: { listForRef: async () => ({ data: { check_runs: ok.checkRuns } }) },
    actions: { createWorkflowDispatch: async (a) => calls.push(['ci', a.ref]) },
  }
  const github = { rest, paginate: async (method) => (method === 'list' ? [held.pr, ok.pr] : ok.files) }
  const core = { info() {}, warning() {} }
  await run({ github, core, context: { repo: { owner: 'o', repo: 'r' } }, authors: 'bot, other' })
  assert.deepEqual(calls, [['merge', 1, 'abc'], ['ci', 'main']])
})
