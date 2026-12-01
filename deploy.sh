#!/bin/bash
# ============================================================
# Soybean Genomics Atlas — Jetstream2 Deployment Script
# Run this on a fresh Ubuntu 22.04 Jetstream2 instance
# Usage: bash deploy_jetstream.sh
# ============================================================
set -e
echo "======================================================"
echo "  Soybean Genomics Atlas — Jetstream2 Deployment"
echo "======================================================"

ATLAS_DIR="/home/ubuntu/soybean_atlas"
REPO="https://github.com/Kubers-dev/Soybean-Genomics-Atlas.git"

# ── Step 1: System packages ──────────────────────────────────
echo ""
echo "[1/8] Installing system packages..."
sudo apt-get update -qq
sudo apt-get install -y \
    python3-pip python3-venv \
    r-base r-base-dev \
    libcurl4-openssl-dev libssl-dev libxml2-dev \
    libfontconfig1-dev libharfbuzz-dev libfribidi-dev \
    libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev \
    librsvg2-bin \
    tabix bgzip \
    ncbi-blast+ \
    nginx \
    git curl wget unzip \
    libz-dev libbz2-dev liblzma-dev \
    build-essential gfortran
echo "✓ System packages installed"

# ── Step 2: Python packages ──────────────────────────────────
echo ""
echo "[2/8] Installing Python packages..."
pip3 install --upgrade pip
pip3 install \
    flask flask-cors \
    pandas numpy scipy \
    openpyxl requests \
    gunicorn
echo "✓ Python packages installed"

# ── Step 3: R packages ───────────────────────────────────────
echo ""
echo "[3/8] Installing R packages (this takes 15-20 min)..."
sudo Rscript - << 'REOF'
options(repos=c(CRAN="https://cloud.r-project.org"))
pkgs <- c("data.table","bigmemory","bigmemory.sri","BH",
          "CMplot","rMVP","BLINK","BiocManager")
for(p in pkgs){
    if(!requireNamespace(p,quietly=TRUE)){
        cat("Installing",p,"...\n")
        install.packages(p, dependencies=TRUE, quiet=TRUE)
    }
}
cat("R packages done\n")
REOF
echo "✓ R packages installed"

# ── Step 4: Clone repository ─────────────────────────────────
echo ""
echo "[4/8] Cloning Soybean Genomics Atlas..."
mkdir -p $ATLAS_DIR
cd $ATLAS_DIR
if [ -d "Soybean-Genomics-Atlas" ]; then
    cd Soybean-Genomics-Atlas && git pull && cd ..
else
    git clone $REPO
fi
echo "✓ Repository cloned"

# ── Step 5: Install LDBlockShow binaries ─────────────────────
echo ""
echo "[5/8] Installing LDBlockShow..."
mkdir -p $ATLAS_DIR/LD_Block_Server/bin
cd $ATLAS_DIR/LD_Block_Server

# Download LDBlockShow
wget -q "https://github.com/hewm2008/LDBlockShow/releases/download/v1.42/LDBlockShow_v1.42_Linux_x86_64.tar.gz" \
    -O LDBlockShow.tar.gz 2>/dev/null || \
curl -sL "https://github.com/hewm2008/LDBlockShow/releases/download/v1.42/LDBlockShow_v1.42_Linux_x86_64.tar.gz" \
    -o LDBlockShow.tar.gz

tar -xzf LDBlockShow.tar.gz --strip-components=1 2>/dev/null || true
cp bin/LDBlockShow $ATLAS_DIR/LD_Block_Server/bin/ 2>/dev/null || true
cp bin/ShowLDSVG   $ATLAS_DIR/LD_Block_Server/bin/ 2>/dev/null || true
chmod +x $ATLAS_DIR/LD_Block_Server/bin/LDBlockShow 2>/dev/null || true
chmod +x $ATLAS_DIR/LD_Block_Server/bin/ShowLDSVG   2>/dev/null || true
echo "✓ LDBlockShow installed"

# ── Step 6: Download reference data ──────────────────────────
echo ""
echo "[6/8] Downloading reference data..."
DATA_DIR="$ATLAS_DIR/Soybean-Genomics-Atlas/data/a6"
mkdir -p $DATA_DIR

# A6 GFF3
if [ ! -f "$DATA_DIR/glyma.Wm82.gnm6.ann1.PKSW.gene_models_main.gff3.gz" ]; then
    echo "  Downloading A6 GFF3..."
    wget -q "https://download.legumefederation.org/data/public/Glycine_max/Wm82.gnm6.ann1.PKSW/glyma.Wm82.gnm6.ann1.PKSW.gene_models_main.gff3.gz" \
        -O "$DATA_DIR/glyma.Wm82.gnm6.ann1.PKSW.gene_models_main.gff3.gz" || \
    echo "  WARNING: GFF3 download failed — upload manually"
fi

# A6 CDS
if [ ! -f "$DATA_DIR/glyma.Wm82.gnm6.ann1.PKSW.cds.fna.gz" ]; then
    echo "  Downloading A6 CDS..."
    wget -q "https://download.legumefederation.org/data/public/Glycine_max/Wm82.gnm6.ann1.PKSW/glyma.Wm82.gnm6.ann1.PKSW.cds.fna.gz" \
        -O "$DATA_DIR/glyma.Wm82.gnm6.ann1.PKSW.cds.fna.gz" || \
    echo "  WARNING: CDS download failed — upload manually"
fi

echo "✓ Reference data ready"

# ── Step 7: Configure nginx ──────────────────────────────────
echo ""
echo "[7/8] Configuring nginx..."
sudo tee /etc/nginx/sites-available/soybean-atlas << 'NGINX'
server {
    listen 80;
    server_name _;
    client_max_body_size 500M;
    proxy_read_timeout 300s;
    proxy_connect_timeout 300s;
    proxy_send_timeout 300s;

    location / {
        proxy_pass http://127.0.0.1:3000;
        proxy_set_header Host $host;
        proxy_set_header X-Real-IP $remote_addr;
        proxy_buffering off;
    }
}
NGINX

sudo ln -sf /etc/nginx/sites-available/soybean-atlas \
            /etc/nginx/sites-enabled/soybean-atlas
sudo rm -f /etc/nginx/sites-enabled/default
sudo nginx -t && sudo systemctl restart nginx
echo "✓ nginx configured"

# ── Step 8: Create systemd services ──────────────────────────
echo ""
echo "[8/8] Creating systemd services..."
SITE="$ATLAS_DIR/Soybean-Genomics-Atlas"

# Create service for each backend
declare -A SERVICES=(
    ["soybean-gwas"]="python3 $SITE/gwas_server.py"
    ["soybean-postgwas"]="python3 $HOME/postgwas_api.py"
    ["soybean-ld"]="python3 $HOME/ld_analysis_api.py"
    ["soybean-clump"]="python3 $HOME/snp_clumping_api.py"
    ["soybean-network"]="python3 $HOME/network_api.py"
    ["soybean-tf"]="python3 $HOME/tf_analysis_api.py"
    ["soybean-mutation"]="python3 $HOME/mutation_api.py"
    ["soybean-proxy"]="python3 $HOME/soybean_server.py"
)

for name in "${!SERVICES[@]}"; do
    cmd="${SERVICES[$name]}"
    sudo tee /etc/systemd/system/${name}.service << EOF
[Unit]
Description=Soybean Atlas - ${name}
After=network.target
Wants=network.target

[Service]
Type=simple
User=ubuntu
WorkingDirectory=$SITE
ExecStart=$cmd
Restart=always
RestartSec=5
Environment=PATH=/usr/local/bin:/usr/bin:/bin:/home/ubuntu/miniconda3/bin
StandardOutput=journal
StandardError=journal

[Install]
WantedBy=multi-user.target
EOF
done

# Copy backend files to home
cp $SITE/postgwas_api.py     ~/postgwas_api.py     2>/dev/null || true
cp $SITE/ld_analysis_api.py  ~/ld_analysis_api.py  2>/dev/null || true
cp $SITE/snp_clumping_api.py ~/snp_clumping_api.py 2>/dev/null || true
cp $SITE/network_api.py      ~/network_api.py      2>/dev/null || true
cp $SITE/tf_analysis_api.py  ~/tf_analysis_api.py  2>/dev/null || true
cp $SITE/mutation_api.py     ~/mutation_api.py     2>/dev/null || true
cp $SITE/soybean_server.py   ~/soybean_server.py   2>/dev/null || true
cp $SITE/postgwas_analysis.py ~/postgwas_analysis.py 2>/dev/null || true

sudo systemctl daemon-reload

# Enable and start all services
for name in "${!SERVICES[@]}"; do
    sudo systemctl enable $name
    sudo systemctl start  $name
done

sleep 5

# ── Health check ─────────────────────────────────────────────
echo ""
echo "======================================================"
echo "  DEPLOYMENT COMPLETE — Health Checks"
echo "======================================================"
PUBLIC_IP=$(curl -s ifconfig.me 2>/dev/null || echo "unknown")

checks=(
    "http://localhost:3000/health"
    "http://localhost:3000/api/postgwas/health"
    "http://localhost:3000/api/ld/health"
    "http://localhost:3000/api/network/health"
    "http://localhost:3000/api/tf/health"
    "http://localhost:3000/api/clump/health"
)

all_ok=true
for url in "${checks[@]}"; do
    result=$(curl -s -o /dev/null -w "%{http_code}" $url 2>/dev/null)
    if [ "$result" = "200" ]; then
        echo "  ✓ $url"
    else
        echo "  ✗ $url (HTTP $result)"
        all_ok=false
    fi
done

echo ""
if [ "$all_ok" = true ]; then
    echo "  ✅ ALL SERVICES RUNNING"
    echo ""
    echo "  🌐 Atlas URL: http://$PUBLIC_IP"
    echo "  📊 Share this URL with collaborators"
else
    echo "  ⚠️  Some services failed — check with:"
    echo "  sudo journalctl -u soybean-proxy -n 50"
fi
echo "======================================================"
