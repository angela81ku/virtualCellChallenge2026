# Compute environment requirements

> For whoever takes over building the cloud environment. **You do not need to read the whole
> conversation** -- the specs, the measured numbers, and why they are these numbers are here.
>
> Last updated 2026-09-15. Every number was measured on an Apple M1 / 8 GB RAM.

> **2026-09-16 update**: AWS `r6i.2xlarge` (8 vCPU / 61 GB RAM) has now run the whole pipeline
> successfully, with `vcc prep` peaking at 17.7 GiB in 2:46 and producing a 3.1 GB `.vcc`.
> Provisioning steps in [`aws_setup.md`](aws_setup.md).

## TL;DR

| | Spec | When it is needed |
|---|---|---|
| **RAM** | **64 GB** (32 GB minimum) | **needed now** -- `vcc prep` wants 22 GiB |
| Disk | 250-500 GB, **must persist** | now |
| CPU | 8 vCPU or more | now |
| GPU | 24-48 GB VRAM | maybe week 5; **request the quota now** |

**In one sentence**: fix RAM and persistent disk first; the GPU may never get used, but its
**quota request has to go in now**.

---

## Why 64 GB of RAM (a hard limit, not a "nice to have")

The submission is **360,000 cells x 18,533 genes**, and real cells carry about 5,795 non-zeros
each → about **2.09 billion stored entries**.

Measured 2026-09-15, in the official tool's own words:

```
This prediction has 2,086,123,310 stored entries (5,795 per cell);
packaging it may need about 22 GiB of RAM, more than the ~8 GiB total
on this machine. `vcc prep` may be killed by the OS with no error message.
```

`vcc prep` has **no streaming or low-memory mode** (we read all of `--help`).

The measured peak is **17.7 GiB** (slightly below the official estimate of 22 GiB, but still
3.5x what is available on the Mac). A 61 GB machine uses 29% of its memory, which is
comfortable; 32 GB is also enough, but leaves little room to do anything else at the same time.

### Do not try to work around it by lowering density

Fitting into 8 GB would mean cutting expressed genes per cell from 5,795 to about **1,580**.
That is not a modelling choice, it is crippling the prediction -- it would look like a third of
the sequencing depth. The official density cap is 13,200/cell, which means Arc **expects**
submissions to be this dense.

### The current split

```
local M1, 8 GB   ->  generate the h5ad (streamed write, peak 0.63 GB, 16 minutes, a 4.95 GB file)
the machine we need  ->  vcc prep (22 GiB RAM) + vcc submit
```

**But running the whole pipeline in the cloud is better**: that h5ad is 5 GB, and during the
final sprint it gets transferred twice a day. The code stays in git; only the `.vcc` goes to Arc.

---

## Requirements by phase

| Phase | Work | RAM | Disk | GPU |
|---|---|---|---|---|
| Now | generate submissions, `vcc prep`, `vcc submit` | **32-64 GB** | 50 GB | ✗ |
| Weeks 3-5 | download and process public Perturb-seq, pseudobulk, DE | **64 GB** | **250-500 GB** | ✗ |
| Weeks 5-7 (maybe) | fine-tune Arc's State | 64 GB | 500 GB | **24-48 GB VRAM** |
| 10/22-11/5 | final sprint, at most 2 submissions per day | 64 GB | 500 GB | depends on the above |

How much public data (**corrected 2026-09-16**):

We originally wrote "the essential subset is enough, genome-wide is unnecessary" -- **that was
wrong**. Measured overlap: Replogle **genome-wide 214/300 (71%)**, **essential panel 0/300**
(Arc deliberately avoided essential genes).

→ We need **K562 genome-wide: about 2 million cells, 30-50 GB**. A 250 GB disk holds it, but do
not forget to count the space when adding other large datasets. See [`datasets.md`](datasets.md).

---

## Recommended specs

Using AWS as the example (find the equivalents elsewhere):

| Purpose | Instance | Spec | Approximate price |
|---|---|---|---|
| Main (data processing, prep, submit) | `r6i.2xlarge` | 8 vCPU / **64 GB RAM** | ~$0.50/h (spot ~$0.15) |
| Budget version | `r6i.xlarge` | 4 vCPU / 32 GB RAM | ~$0.25/h |
| GPU (only start one if we really fine-tune) | `g5.2xlarge` | A10G **24 GB VRAM** | ~$1.2/h |
| Persistent disk | EBS gp3 | 250 GB | ~$20/month |

About 100 CPU hours + 30 GPU hours over six weeks: **$150-250**.

> Prices are from 2026-05; **check the pricing page before starting anything**.

### The key architecture: separate the disk from the machine

A persistent disk (EBS / a RunPod network volume) **exists independently of the machine**.
The environment, the data and the submissions all live on the disk; changing instance type
changes only the machine, leaving the files completely untouched.

This is how "no platform migration" is actually implemented -- and it makes "shut the machine
down" a zero-risk decision, so nothing idles burning money just because rebuilding feels like a
hassle.

---

## The one thing to do right now: request GPU quota

**On a new AWS / GCP account, GPU quota defaults to 0. It has to be requested, may take days,
and may be refused.**

If we decide in late October to "try fine-tuning State" and then get stuck in quota review, the
11/5 deadline is a week away.

→ If there is any chance of using a GPU, **send the request today**. Not using it costs nothing.

AWS: Service Quotas → EC2 → `Running On-Demand G and VT instances` (the unit is vCPUs;
`g5.2xlarge` needs 8).

---

## Three guardrails that must be set

1. **Billing alarms**: one at $100 and one at $300. Forgetting to stop a GPU machine is the
   most common accident
2. **Use spot instances for data processing**: roughly 3x cheaper, and an interruption just
   means re-running
3. **Stop machines without deleting disks**: keep the EBS / volume, so files survive an
   instance-type change

---

## Implementation path

**Decision: AWS, built by hand in the console this week.** Full steps in
**[`aws_setup.md`](aws_setup.md)**.

The worry that "neither of us knows AWS, so use something simple first" does not hold up once
thought through -- what is hard is IAM policy, VPC design, ECS/EKS, and **we need none of them**.
All you need is 1 EC2 instance + 1 EBS volume + 1 SSH rule: an afternoon's work, not three days.

Order (details all in `aws_setup.md`):

1. Open the account → **set the billing alarms first** (one at $100, one at $300)
2. **Send both quota requests** (standard instances + GPU) -- they involve waiting, so do them first
3. In the console: key pair → security group → EBS 250 GB → EC2 `r6i.2xlarge`
4. SSH in and run `bash scripts/cloud_setup.sh`
5. Run the acceptance checklist and confirm `vcc prep` no longer prints the RAM warning

### Terraform comes after, not before

Once the machine definitely works, rewrite it in Terraform, then `destroy` + `apply` to verify
it rebuilds exactly the same result.

**Writing against a target you already understand is far faster than guessing against
documentation**, and the project is not blocked meanwhile.
`scripts/cloud_setup.sh` and `aws_setup.md` *are* the specification.

### What actually counts on a CV

| Phrasing | Signal |
|---|---|
| "Ran analyses on EC2" | almost none. Starting a VM is a ten-minute job |
| "Managed infrastructure with Terraform, ensured reproducibility with Docker, automated with GitHub Actions" | **this** |

The difference is infrastructure as code, not which cloud you used.
**The challenge can be completed without Terraform; having it is a CV bonus. Do not let it get
in the way of 11/5.**

---

## What not to do

Avoid over-building -- this is a six-week project, not a product:

- ✗ Kubernetes
- ✗ Multiple environments (dev / staging / prod)
- ✗ A self-hosted CI runner (GitHub Actions' free tier is enough)
- ✗ Your own monitoring (billing alarms suffice)
- ✗ Putting the 631 MB of official data in version control (already blocked by `.gitignore`)

---

## Acceptance: once the environment is built

Run this in order on the new machine; if it all passes, the environment is correct:

```bash
git clone https://github.com/angela81ku/virtualCellChallenge2026.git
cd virtualCellChallenge2026
uv sync --all-extras
uv run pytest tests/ -q                    # expect 58 passed; no official data needed

# download the official data (about 631 MB)
uv tool install vcc-cli                    # note: vcc-cli, not vcc
vcc login --token-stdin
vcc datasets download controls -d data/controls

uv run python scripts/00_inspect_controls.py    # inventory, verifying the data is intact
uv run python scripts/30_make_submission.py     # generate a submission, about 16 minutes

vcc prep submissions/control_sample.h5ad \
    -g data/controls/gene_names.csv \
    --perts data/controls/pert_counts.csv \
    --dry-run                                    # this step warns on an 8 GB machine
```

When the last step stops printing the RAM warning, the machine is good enough.

Related documents: [`../CLAUDE.md`](../CLAUDE.md) (project context and red lines),
[`decisions.md`](decisions.md) (decision log),
[`data_inventory.md`](data_inventory.md) (data inventory)
