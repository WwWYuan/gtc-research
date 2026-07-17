# Azure handoff — oracle ceiling

## Decision

Use one Ubuntu 22.04 CPU-optimised VM, preferably `Standard_F16s_v2` (16 vCPU,
32 GiB RAM), and set `GTC_ORACLE_CORES=12`. The runner uses Linux `mclapply`,
leaving four vCPUs for the OS, disk flushes, RQMC overhead, and final merging.
A single VM is preferable to Azure Batch here: pseudo-true family checkpoints
are shared within the run, 25-replicate chunks are already independent/resumable,
and a second orchestration layer would add cost without improving the design.

Do **not** choose an NC/T4/A100 GPU VM for the current code. `nvmix` and this
runner call CPU code only (`dgStudentcopula()` under `mclapply`); there is no
CUDA, OpenCL, torch, or GPU-array path. A GPU would therefore be idle. A real
GPU version needs a separate CUDA port of the grouped-t density plus a numerical
equivalence study; it is not a safe drop-in acceleration for this contract run.

Estimated workload: the local serial O1 run implies about 47 serial CPU-hours.
The full O1 plus O2-KL-anchor workload is about 1.7 times that density work.
On 12 effective Azure workers, budget **8--12 wall-clock hours**. This is a
planning estimate only; run the smoke and inspect the first 25-replicate chunk
before committing to the production run.

Azure for Students supplies $100 credit for one year, but VM prices and quota
availability depend on region.  Check the portal's displayed price before
creating the VM; do not assume a particular region has F16s_v2 quota.

## 1. Create the VM

On your own machine (with Azure CLI installed and `az login` completed):

```sh
RG=gtc-oracle-rg
LOC=westeurope                 # change if this SKU/quota is unavailable
VM=gtc-oracle-f16
USER=azureuser
MY_IP="$(curl -4 -s https://ifconfig.me)/32"

az group create --name "$RG" --location "$LOC"
az network nsg create --resource-group "$RG" --name "$VM-nsg"
az network nsg rule create --resource-group "$RG" --nsg-name "$VM-nsg" \
  --name allow-ssh-from-me --priority 1000 --direction Inbound --access Allow \
  --protocol Tcp --destination-port-ranges 22 --source-address-prefixes "$MY_IP"
az vm create --resource-group "$RG" --name "$VM" --image Ubuntu2204 \
  --size Standard_F16s_v2 --admin-username "$USER" \
  --ssh-key-values ~/.ssh/id_ed25519.pub --nsg "$VM-nsg" \
  --os-disk-size-gb 128 --storage-sku StandardSSD_LRS --public-ip-sku Standard
az vm show -d -g "$RG" -n "$VM" --query publicIps -o tsv
```

If creation fails due to quota/SKU, use the portal's quota request flow or try
another region. Do **not** silently substitute a smaller VM: use at least 16
vCPU / 32 GiB, or reduce workers deliberately to `vCPU - 4`.

Set an Azure Portal auto-shutdown time as a cost backstop, but choose a time
after the expected run completion.  A shutdown is safe only because chunks are
durable; it still interrupts the currently executing 25-replicate chunk.

## 2. Upload and prepare

```sh
IP="<the-public-IP-above>"
rsync -az --delete \
  --exclude '.git' --exclude 'Output' --exclude 'dashboard' \
  --exclude 'scripts/chapter4/v4_GTCScreening/results' \
  ./ "$USER@$IP:~/Grouped_t_copula/"
ssh "$USER@$IP" 'cd ~/Grouped_t_copula && bash scripts/chapter4/v4_GTCScreening/azure/setup_ubuntu.sh'
```

Do not upload local partial `results/oracle_o1_parallel/` checkpoints unless you
intentionally want the Azure run to resume them.  A fresh cloud run is usually
clearer; the deterministic seeds make it reproducible.

## 3. Smoke, then launch in tmux

```sh
ssh "$USER@$IP"
cd ~/Grouped_t_copula
Rscript scripts/chapter4/v4_GTCScreening/run_oracle_o1_parallel.R smoke
tmux new -s oracle
GTC_ORACLE_CORES=12 bash scripts/chapter4/v4_GTCScreening/azure/run_oracle_azure.sh
```

Detach with `Ctrl-b d`; reconnect with `tmux attach -t oracle`.  Progress is in
the terminal and in `results/oracle_o1_parallel/o1/run.log`.  Every 25-replicate
chunk is atomically written under `chunks/`, each family parameter object is an
RDS checkpoint, and each completed cell gets its own summary CSV.  Re-running
the same command validates and skips these checkpoints.

## 4. Validate, download, and deallocate

```sh
# On the VM after completion
tail -n 40 scripts/chapter4/v4_GTCScreening/results/oracle_o1_parallel/o1/run.log
find scripts/chapter4/v4_GTCScreening/results/oracle_o1_parallel/o1/cell_summaries -name '*.csv' | wc -l

# On your computer
rsync -az "$USER@$IP:~/Grouped_t_copula/scripts/chapter4/v4_GTCScreening/results/oracle_o1_parallel/" \
  scripts/chapter4/v4_GTCScreening/results/oracle_o1_parallel/
az vm deallocate -g "$RG" -n "$VM"
```

Deallocate (not merely `sudo shutdown`) to stop compute billing.  Delete the
resource group only after copying the checkpoints and final outputs:

```sh
az group delete --name "$RG" --yes --no-wait
```

## Result locations

The full merged outputs are in `results/oracle_full_azure/final/`; the O1
stage remains separately resumable in `results/oracle_o1_parallel/o1/`.  To
render the report against an alternative result folder, use:

```sh
ORACLE_RESULTS_DIR=/absolute/path/to/final \
Rscript -e 'rmarkdown::render("scripts/chapter4/v4_GTCScreening/report/oracle_ceiling_report.Rmd")'
```

The report change only changes the input folder; it does not alter any data.
