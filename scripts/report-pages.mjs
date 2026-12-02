import { mkdir, writeFile } from "node:fs/promises";

// Read-only diagnostic. Never send the Actions token to the public site.
const repository = process.env.GITHUB_REPOSITORY;
const token = process.env.GH_TOKEN;
if (!repository || !/^[\w.-]+\/[\w.-]+$/.test(repository) || !token) {
  throw new Error("GITHUB_REPOSITORY and a read-only GH_TOKEN are required.");
}
const apiRoot = "https://api.github.com/repos/" + repository;
async function api(path) {
  try {
    const response = await fetch(apiRoot + path, {
      headers: {
        Authorization: "Bearer " + token,
        Accept: "application/vnd.github+json",
        "X-GitHub-Api-Version": "2022-11-28",
      },
      redirect: "error",
      signal: AbortSignal.timeout(10000),
    });
    if (!response.ok) return { status: response.status, data: null };
    return { status: response.status, data: await response.json() };
  } catch (error) {
    return { status: null, error: String(error), data: null };
  }
}
async function publicResponse(url, json = false) {
  try {
    const response = await fetch(url, { cache: "no-store", signal: AbortSignal.timeout(10000) });
    const data = json && response.ok ? await response.json() : null;
    return {
      status: response.status,
      ...(data ? { commit: data.commit ?? null, model: data.model ?? null } : {}),
    };
  } catch (error) {
    return { status: null, error: String(error) };
  }
}
const [owner, name] = repository.split("/");
const site = new URL("https://" + owner.toLowerCase() + ".github.io/" + name + "/");
const [pages, main, runs, home, marker] = await Promise.all([
  api("/pages"),
  api("/git/ref/heads/main"),
  api("/actions/workflows/ci.yml/runs?branch=main&per_page=3"),
  publicResponse(site.href),
  publicResponse(new URL("version.json", site).href, true),
]);
const recent = [];
for (const run of runs.data?.workflow_runs ?? []) {
  const jobs = await api("/actions/runs/" + run.id + "/jobs?per_page=30");
  recent.push({
    id: run.id,
    url: run.html_url,
    sha: run.head_sha,
    status: run.status,
    conclusion: run.conclusion,
    jobsHttp: jobs.status,
    jobs: (jobs.data?.jobs ?? []).map((job) => ({
      id: job.id,
      name: job.name,
      status: job.status,
      conclusion: job.conclusion,
    })),
  });
}
const expectedSha = main.data?.object?.sha ?? null;
const report = {
  site: site.href,
  mainSha: expectedSha,
  pages: {
    http: pages.status,
    buildType: pages.data?.build_type ?? null,
    url: pages.data?.html_url ?? null,
  },
  mainHttp: main.status,
  runsHttp: runs.status,
  recent,
  public: { home, marker, matchesMain: Boolean(expectedSha && marker.commit === expectedSha) },
  note: "Diagnostic only; a 404 from the API can mean missing configuration or insufficient permission. A successful diagnostic does not mean a successful deployment.",
};
await mkdir("artifacts", { recursive: true });
await writeFile("artifacts/pages-status.json", JSON.stringify(report, null, 2) + "\n");
console.log(JSON.stringify(report, null, 2));
