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
    issues: [],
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
  'needs-decision label': { pr: { labels: labels('needs-decision') } },
  'needs-decision label on a linked issue': {
    issues: [{ number: 7, labels: ['in-review'] }, { number: 8, labels: ['math', 'needs-decision'] }],
  },
  'workflow change': { files: [{ filename: '.github/workflows/ci.yml' }] },
  'skill change': { files: [{ filename: '.agents/skills/triage/SKILL.md' }] },
  'skill link change': { files: [{ filename: '.claude/skills' }] },
  'procedure change': { files: [{ filename: 'docs/workflow.md' }] },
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

test('merges when linked issues have other labels', () => {
  assert.equal(blockingReason(example({ issues: [{ number: 7, labels: ['in-review', 'math'] }] })), null)
})

test('merges math reviewed by two providers', () => {
  const statuses = [status('review/independent', 'anthropic'), status('review/second', 'openai')]
  assert.equal(blockingReason(example({ pr: { labels: labels('math') }, statuses })), null)
})

// Runs the workflow on one pull request that may merge and one on hold, and records what it does
async function simulate({ branchSha = 'abc', issues = [], fail = [] } = {}) {
  const calls = []
  const warnings = []
  const act = (name, describe) => async (a) => {
    if (fail.includes(name)) throw new Error('refused')
    calls.push([name, ...describe(a)])
  }
  const head = (ref) => ({ sha: 'abc', ref, repo: { full_name: 'o/r' } })
  const ok = example({ pr: { head: head('issue-7') } })
  const held = example({ pr: { number: 2, labels: labels('hold'), head: head('issue-8') } })
  const refs = [{ ref: 'refs/heads/issue-70', object: { sha: 'abc' } }]
  if (branchSha) refs.push({ ref: 'refs/heads/issue-7', object: { sha: branchSha } })
  const rest = {
    pulls: { list: 'list', listFiles: 'files', merge: act('merge', (a) => [a.pull_number, a.sha]) },
    repos: { getCombinedStatusForRef: async () => ({ data: { statuses: ok.statuses } }) },
    checks: { listForRef: async () => ({ data: { check_runs: ok.checkRuns } }) },
    issues: { update: act('close', (a) => [a.issue_number, a.state]) },
    git: { listMatchingRefs: async () => ({ data: refs }), deleteRef: act('delete', (a) => [a.ref]) },
    actions: { createWorkflowDispatch: act('ci', (a) => [a.ref]) },
  }
  const github = {
    rest,
    paginate: async (method) => (method === 'list' ? [held.pr, ok.pr] : ok.files),
    graphql: async () => {
      if (fail.includes('graphql')) throw new Error('refused')
      return { repository: { pullRequest: { closingIssuesReferences: { nodes: issues } } } }
    },
  }
  const core = { info() {}, warning: (message) => warnings.push(message) }
  await run({ github, core, context: { repo: { owner: 'o', repo: 'r' } }, authors: 'bot, other' })
  return { calls, warnings }
}
const issue = (number, state = 'OPEN', nameWithOwner = 'o/r', ...names) => ({
  number, state, repository: { nameWithOwner }, labels: { nodes: labels(...names) },
})
const merge = ['merge', 1, 'abc']
const deleteBranch = ['delete', 'heads/issue-7']
const ci = ['ci', 'main']

test('run merges the reviewed commit, tidies up, then starts CI on main', async () => {
  const { calls, warnings } = await simulate({ issues: [issue(7)] })
  assert.deepEqual(calls, [merge, ['close', 7, 'closed'], deleteBranch, ci])
  assert.deepEqual(warnings, [])
})

test('closes only open issues in this repository', async () => {
  const { calls } = await simulate({ issues: [issue(7, 'CLOSED'), issue(8, 'OPEN', 'x/y'), issue(9)] })
  assert.deepEqual(calls, [merge, ['close', 9, 'closed'], deleteBranch, ci])
})

test('waits for a decision on an open linked issue in this repository', async () => {
  const waiting = await simulate({ issues: [issue(7), issue(8, 'OPEN', 'o/r', 'needs-decision')] })
  assert.deepEqual(waiting.calls, [])
  const settled = [issue(7, 'CLOSED', 'o/r', 'needs-decision'), issue(8, 'OPEN', 'x/y', 'needs-decision')]
  assert.deepEqual((await simulate({ issues: settled })).calls, [merge, deleteBranch, ci])
})

test('does not merge if the linked issues cannot be read', async () => {
  const { calls, warnings } = await simulate({ fail: ['graphql'] })
  assert.deepEqual(calls, [])
  assert.equal(warnings.length, 2)
})

test('keeps a branch with newer commits', async () => {
  assert.deepEqual((await simulate({ branchSha: 'def' })).calls, [merge, ci])
})

test('accepts that GitHub already deleted the branch', async () => {
  const { calls, warnings } = await simulate({ branchSha: null })
  assert.deepEqual(calls, [merge, ci])
  assert.deepEqual(warnings, [])
})

test('a failed tidy-up only warns', async () => {
  const { calls, warnings } = await simulate({ issues: [issue(7)], fail: ['close', 'delete'] })
  assert.deepEqual(calls, [merge, ci])
  assert.equal(warnings.length, 2)
})

test('a failed merge closes and deletes nothing', async () => {
  const { calls, warnings } = await simulate({ issues: [issue(7)], fail: ['merge'] })
  assert.deepEqual(calls, [])
  assert.equal(warnings.length, 1)
})
