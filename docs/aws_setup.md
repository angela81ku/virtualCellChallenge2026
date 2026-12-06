# AWS environment setup (week one)

> Goal: one machine with 64 GB of RAM plus a disk that will not disappear, able to run
> `vcc prep` through to a submission.
>
> **Build it by hand in the console first; do not start with Terraform.** Reasoning in
> [`decisions.md`](decisions.md) (the 2026-09-15 entry).
>
> The AWS console's layout changes occasionally, so the steps below name **features** rather
> than saying "click the third thing in the top left".

---

## 0. Before you start

You need: a credit card, an email address, and about two hours.

**Do not open one account each.** Open one, and the other person signs in with an IAM user
(Console → IAM → Users → Create user, granting `AdministratorAccess`).
Two accounts become two disks, two copies of the data and two bills.

---

## 1. Account and billing alarm ⏱️ 20 minutes

### 1.1 Open the account

[aws.amazon.com](https://aws.amazon.com) → Create an AWS Account.

**Choose the Paid plan, not Free.** Both give $200 of credits; the difference is that on Free,
"Access to all AWS services and features" is ✗ -- `r6i` (memory-optimised) and `g5` (GPU) are
quite likely not in its select services, and the `t` family has no 64 GB option. On top of that,
the six-week estimate of $150-250 will exceed $200 of credits anyway, and on the Free plan
crossing the threshold stops service **or even closes the account automatically**. Being locked
out while running the final submission on 3 November is unrecoverable.

Choosing Paid does not mean spending more -- you still get the credits, and actual out-of-pocket
cost is roughly $0-50. Cost control comes from the budget alerts in the next step, not from the
plan.

### 1.2 Create a budget and alerts

In the left nav, **Budgets and Planning → Budgets** → Create budget.

> Do not use a CloudWatch billing alarm (the old approach). AWS Budgets does not require
> enabling anything in Billing preferences first, does not care about regions, and can alert on
> the **forecast** amount -- warning you before the money is actually spent.

| Field | Value |
|---|---|
| Budget type | **Cost budget** |
| Period | Monthly |
| Budget amount | **300** USD |

Add two entries under **Alert thresholds** (one budget can have several thresholds; you do not
need two budgets):

| Condition | Equals | Meaning |
|---|---|---|
| Actual cost > **33%** | $100 | Heads up: spending faster than expected |
| Actual cost > **100%** | $300 | Warning: go and stop the machine now |

If you like, add a third, `Forecasted cost > 100%` -- it warns when the current rate **will**
exceed the budget, which is more useful than finding out afterwards.

⚠️ **Remember to click the confirmation link in your inbox** -- an unconfirmed subscription
sends no mail, which is the same as not setting it up.

## 2. Send the quota requests ⏱️ 10 minutes (then wait)

**This step has nothing to do with building the machine, but do it first, because it involves
waiting for review.**

Type `Service Quotas` in the search bar at the top → **AWS services** in the left nav → search
`EC2` → **Amazon Elastic Compute Cloud (Amazon EC2)**.

⚠️ **EC2 quotas are per region.** The Billing page's top right shows `Global`, but once you are
in Service Quotas you **must switch the region to `us-east-1` (N. Virginia) before sending the
request** -- requesting it in another region still blocks you when you start a machine in
`us-east-1`. Creating the EBS volume and launching EC2 later must use the same region.

### 2.1 Standard instance quota (needed for `r6i.2xlarge`)

Search **`Running On-Demand Standard (A, C, D, H, I, M, R, T, Z) instances`**.

⚠️ **A new account often defaults to only 5 vCPUs. `r6i.2xlarge` is 8 vCPUs and simply will not
start.**

Look at the current Applied quota value and **press Request increase if it is below 16**, asking
for **16**. (16 = one 8 vCPU machine with room to spare; do not ask for too much at once, as
over-asking tends to get refused.)

This usually takes a few hours to a day, with an email on approval -- no need to watch it.

### 2.2 GPU quota (even if you are not sure you will use it)

Search **`Running On-Demand G and VT instances`** and request **8 vCPUs** (the size of a
`g5.2xlarge`).

> Even if we never use a GPU, requesting costs nothing. But a new account defaults to **0**, and
> review can take days or be refused -- discovering you are stuck in late October leaves a week
> before the 11/5 deadline.
>
> **Requesting GPU from 0 is sometimes refused or asked to justify the use case.** If refused,
> reply in that support case explaining it is machine-learning research on single-cell
> perturbation prediction (the Arc Institute Virtual Cell Challenge), which usually gets it
> approved. Keep the case number.

**Once both are sent you can continue to the next step without waiting.** The machine cannot
start before the standard quota arrives, but all the preparatory setup can be finished first.

---

## 3. Key pair ⏱️ 5 minutes

EC2 → Network & Security → **Key Pairs** → Create key pair

- Name: `vcc-team`
- Type: **ED25519**
- Format: **.pem**

The browser downloads `vcc-team.pem`, and **it downloads only once**.

```bash
mkdir -p ~/.ssh
mv ~/Downloads/vcc-team.pem ~/.ssh/
chmod 400 ~/.ssh/vcc-team.pem
```

Without `chmod 400`, SSH refuses to use the key.

Get the file to your teammate securely (**not by email or Slack, and absolutely never in git**).

---

## 4. Security group ⏱️ 5 minutes

EC2 → Network & Security → **Security Groups** → Create security group

- Name: `vcc-ssh`
- VPC: **leave the default one** (do not create your own VPC)

Inbound rules → Add rule:

| Type | Source | Note |
|---|---|---|
| SSH (22) | **My IP** | open only to your current IP |

⚠️ **Do not choose `0.0.0.0/0` (Anywhere).** That opens SSH to the whole world, and scanning
login attempts start within minutes.

> A home IP changes (restarting the modem, moving to a different cafe). When you cannot connect,
> come back and press My IP again. If your teammate is elsewhere, add a second rule for their IP.

Leave Outbound at the default (fully open) -- the machine needs to download packages and data.

---

## 5. EBS data volume ⏱️ 5 minutes

EC2 → Elastic Block Store → **Volumes** → Create volume

| Field | Value |
|---|---|
| Type | **gp3** |
| Size | **250 GiB** |
| Availability Zone | **write this down**, e.g. `us-east-1a` |
| Tags | Name = `vcc-data` |

⚠️ **Note the Availability Zone.** When launching EC2 in the next step you must pick **the same
AZ**; a volume in a different AZ cannot attach to the machine, and it cannot be changed
afterwards.

> This is the **data volume**, separate from the machine's root disk. The machine can be deleted
> and rebuilt; this volume stays. That is how "change instance type without moving files" is
> actually implemented.

---

## 6. The EC2 machine ⏱️ 10 minutes

EC2 → Instances → **Launch instances**

| Field | Value |
|---|---|
| Name | `vcc-workstation` |
| AMI | **Ubuntu Server 24.04 LTS** (64-bit x86) |
| Instance type | **`r6i.2xlarge`** (8 vCPU / 64 GiB) |
| Key pair | `vcc-team` |
| Security group | select the existing **`vcc-ssh`** |
| Root volume | **60 GiB** gp3 (the default 8 GiB is too small; packages and caches fill it) |
| Subnet | **pick the same AZ as `vcc-data`** |

⚠️ **Do not** casually add a second volume here -- a volume created that way defaults to being
deleted along with the machine. We want the independently existing one, attached manually in the
next step.

Launch.

### 6.1 Attach the data volume

EC2 → Volumes → select `vcc-data` → Actions → **Attach volume**
→ pick `vcc-workstation` as the Instance → enter `/dev/sdf` as the Device name.

### 6.2 SSH in

Instances → select the machine → copy the **Public IPv4 DNS**:

```bash
ssh -i ~/.ssh/vcc-team.pem ubuntu@<paste the Public IPv4 DNS>
```

⚠️ **The public IP changes on every stop/start.** Check the console before each connection.
(An Elastic IP avoids this, but that IP is charged while the machine is stopped, so skip it for
now.)

---

## 7. Setup on the machine ⏱️ 15 minutes

The repo has a script; just run it:

```bash
sudo apt-get update && sudo apt-get install -y git
git clone https://github.com/angela81ku/virtualCellChallenge2026.git
cd virtualCellChallenge2026
bash scripts/cloud_setup.sh
```

Run non-interactively via `ssh host '...'` there is no tty, so the pre-format confirmation hangs.
Check which disk it is yourself with `lsblk` first, then skip the prompt with
`VCC_ASSUME_YES=1 bash scripts/cloud_setup.sh`.

> ⚠️ `r6i` is a Nitro instance type, so the disk is actually called **`/dev/nvme1n1`**, nothing
> like the `/dev/sdf` you entered when attaching. The script detects this automatically and is
> unaffected.

What the script does: formats and mounts the data volume (**only the first time; it never
reformats when a filesystem is already there**), writes `/etc/fstab` so it mounts automatically
on reboot, installs `uv`, builds the environment, and installs `vcc-cli`.

When it finishes, follow the next steps it prints.

---

## 8. Acceptance ⏱️ 30 minutes (mostly waiting)

```bash
uv run pytest tests/ -q                          # expect 58 passed
vcc login --token-stdin                          # API key from portal -> Account -> Credentials
vcc datasets download controls -d $VCC_DATA_DIR  # about 631 MB
uv run python scripts/00_inspect_controls.py     # inventory, verifying the data is intact
uv run python scripts/30_make_submission.py      # about 16 minutes
vcc prep submissions/control_sample.h5ad \
    -g $VCC_DATA_DIR/gene_names.csv \
    --perts $VCC_DATA_DIR/pert_counts.csv --dry-run
```

**When the last step stops printing the RAM warning, the machine is good to go.**

On the M1 it says `may need about 22 GiB of RAM, more than the ~8 GiB on this machine`; on the
64 GB machine that passage should disappear.

---

## 9. Day-to-day use

### Always stop it when not in use

EC2 → Instances → Instance state → **Stop instance**

- **Stop**: compute charges end, the disks stay, the data is all there ✅
- **Terminate**: the machine and root disk are deleted. `vcc-data` is independent so it
  survives, but **do not make a habit of this**

One `r6i.2xlarge` left running for a forgotten week is about **$84**. Once stopped you only pay
for EBS (250 GB is about $20/month).

### Changing instance type (when you need a GPU later)

1. Stop instance
2. Actions → Instance settings → **Change instance type** → pick `g5.2xlarge`
3. Start

**The disk is untouched, the environment is untouched, the data is untouched.** That is the whole
point of this architecture.

---

## 10. Later: rewrite it in Terraform

Once this machine definitely works, rewrite it in Terraform, then `destroy` + `apply` to verify
it rebuilds exactly the same result.

**Writing against a target you already understand is far faster than guessing against
documentation**, and the project is not blocked meanwhile.

`scripts/cloud_setup.sh` and this document *are* the specification.

---

## Common sticking points

| Symptom | Cause |
|---|---|
| vCPU limit exceeded on launch | the standard instance quota has not arrived yet (step 2.1) |
| SSH times out with no response | the IP changed, or the security group's My IP has gone stale |
| `Permission denied (publickey)` | the `.pem` has no `chmod 400`, or the wrong user (the Ubuntu AMI uses `ubuntu`, not `ec2-user`) |
| The volume will not attach | the AZ does not match (the warning in step 5) |
| `/data` is gone after a reboot | `/etc/fstab` was not written (`cloud_setup.sh` handles this) |
| Budget alerts send no mail | the confirmation link was not clicked |
| Quota requested but it still will not launch | the request's region differs from the machine's region (the warning in step 2) |
