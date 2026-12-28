// Rules for merging agents' pull requests without a person. See docs/workflow.md.

const BLOCKING_LABELS = ['hold', 'needs-decision']
// Only the maintainer merges changes to these. The last three hold the agents' own procedures
const PROTECTED_PATHS = ['.github/', '.agents/', '.claude/', 'docs/workflow.md']
// Changes here need two reviews from different providers, as does the label "math"
const MATH_PATHS = ['docs/specs/', 'tests/reference/']
const MAX_FILES = 300

// Reason not to merge, or null if the pull request may be merged
function blockingReason({ pr, issues, files, statuses, checkRuns, authors, repo }) {
  if (pr.draft) return 'draft'
  if (pr.base.ref !== 'main') return 'does not target main'
  if (!pr.head.repo || pr.head.repo.full_name !== repo) return 'comes from a fork'
  if (!authors.includes(pr.user.login)) return 'author is not on the auto-merge list'
  const labels = pr.labels.map((label) => label.name)
  const blocking = labels.find((name) => BLOCKING_LABELS.includes(name))
  if (blocking) return `has the label ${blocking}`
  const undecided = issues.find((issue) => issue.labels.includes('needs-decision'))
  if (undecided) return `linked issue #${undecided.number} has the label needs-decision`

  if (files.length > MAX_FILES) return 'changes too many files'
  const paths = files.flatMap((f) => [f.filename, f.previous_filename].filter(Boolean))
  const within = (prefixes) => paths.some((path) => prefixes.some((p) => path.startsWith(p)))
  if (within(PROTECTED_PATHS)) return 'changes files that the maintainer must approve'

  const ci = checkRuns.filter((c) => c.name === 'ci' && c.app?.slug === 'github-actions')
  if (!ci.length || !ci.every((c) => c.conclusion === 'success')) return 'CI has not passed'

  const required = ['review/independent']
  if (labels.includes('math') || within(MATH_PATHS)) required.push('review/second')
  const providers = []
  for (const name of required) {
    const status = statuses.find((s) => s.context === name)
    if (status?.state !== 'success') return `${name} has not passed`
    const provider = /\bprovider=(\w+)/.exec(status.description ?? '')?.[1]
    if (!provider) return `${name} does not name its provider`
    providers.push(provider.toLowerCase())
  }
  if (new Set(providers).size !== providers.length) return 'both reviews use the same provider'
  return null
}

// Open issues in this repository that merging the pull request would close
async function linkedIssues({ github, owner, repo, number }) {
  const { repository } = await github.graphql(
    `query ($owner: String!, $repo: String!, $number: Int!) {
      repository(owner: $owner, name: $repo) {
        pullRequest(number: $number) {
          closingIssuesReferences(first: 50) {
            nodes { number state repository { nameWithOwner } labels(first: 100) { nodes { name } } }
          }
        }
      }
    }`,
    { owner, repo, number },
  )
  return repository.pullRequest.closingIssuesReferences.nodes
    .filter((issue) => issue.state === 'OPEN' && issue.repository.nameWithOwner === `${owner}/${repo}`)
    .map((issue) => ({ number: issue.number, labels: issue.labels.nodes.map((label) => label.name) }))
}

// GitHub didn't do these two steps after a merge by the workflow's token. A failure here only
// leaves something to tidy up, so it never stops the other merges.
async function cleanUp({ github, core, owner, repo, pr, issues }) {
  const attempt = async (what, action) => {
    try {
      await action()
    } catch (error) {
      core.warning(`#${pr.number}: could not ${what}, ${error.message}`)
    }
  }
  await attempt('close its issues', async () => {
    for (const issue of issues) {
      await github.rest.issues.update({
        owner, repo, issue_number: issue.number, state: 'closed', state_reason: 'completed',
      })
      core.info(`#${pr.number}: closed issue #${issue.number}`)
    }
  })
  await attempt('delete its branch', async () => {
    const ref = `heads/${pr.head.ref}`
    const { data: refs } = await github.rest.git.listMatchingRefs({ owner, repo, ref })
    const branch = refs.find((r) => r.ref === `refs/${ref}`)
    if (!branch) return
    // Keep a branch that has gained commits since the merge
    if (branch.object.sha !== pr.head.sha) {
      core.info(`#${pr.number}: kept its branch, which has newer commits`)
      return
    }
    await github.rest.git.deleteRef({ owner, repo, ref })
    core.info(`#${pr.number}: deleted its branch`)
  })
}

async function run({ github, context, core, authors }) {
  const { owner, repo } = context.repo
  const authorList = authors.split(',').map((a) => a.trim()).filter(Boolean)
  const prs = await github.paginate(github.rest.pulls.list, { owner, repo, state: 'open', per_page: 100 })
  let merged = false
  for (const pr of prs.sort((a, b) => a.number - b.number)) {
    const sha = pr.head.sha
    const files = await github.paginate(github.rest.pulls.listFiles, { owner, repo, pull_number: pr.number, per_page: 100 })
    // Statuses and checks belong to the exact commit, so a new push needs new reviews
    const { data: combined } = await github.rest.repos.getCombinedStatusForRef({ owner, repo, ref: sha, per_page: 100 })
    const { data: checks } = await github.rest.checks.listForRef({ owner, repo, ref: sha, check_name: 'ci', filter: 'latest' })
    let issues
    try {
      issues = await linkedIssues({ github, owner, repo, number: pr.number })
    } catch (error) {
      core.warning(`#${pr.number}: not merged, could not read its linked issues, ${error.message}`)
      continue
    }
    const reason = blockingReason({
      pr, issues, files, statuses: combined.statuses, checkRuns: checks.check_runs, authors: authorList, repo: `${owner}/${repo}`,
    })
    if (reason) {
      core.info(`#${pr.number}: not merged, ${reason}`)
      continue
    }
    try {
      // GitHub refuses if the branch has moved on from the reviewed commit
      await github.rest.pulls.merge({ owner, repo, pull_number: pr.number, sha, merge_method: 'squash' })
      merged = true
      core.info(`#${pr.number}: merged`)
    } catch (error) {
      core.warning(`#${pr.number}: could not be merged, ${error.message}`)
      continue
    }
    await cleanUp({ github, core, owner, repo, pr, issues })
  }
  if (merged) {
    await github.rest.actions.createWorkflowDispatch({ owner, repo, workflow_id: 'ci.yml', ref: 'main' })
  }
}

module.exports = { blockingReason, run }
