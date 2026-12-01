#!/bin/bash
echo "Starting Soybean Genomics Atlas servers..."
cd /mnt/g/soybean_atlas/WEBSITE/Soybean-Genomics-Atlas

pkill -f "gwas_server\|gbs_api\|mutation_api\|postgwas_api\|ld_analysis_api\|soybean_server" 2>/dev/null
sleep 2

python3 gwas_server.py > /tmp/gwas.log 2>&1 &
python3 gbs-backend/gbs_api.py > /tmp/gbs.log 2>&1 &
python3 ~/mutation_api.py > /tmp/mutation.log 2>&1 &
python3 ~/postgwas_api.py > /tmp/postgwas.log 2>&1 &
python3 ~/ld_analysis_api.py > /tmp/ld.log 2>&1 &
python3 ~/snp_clumping_api.py > /tmp/clump.log 2>&1 &
python3 ~/network_api.py > /tmp/network.log 2>&1 &
python3 ~/tf_analysis_api.py > /tmp/tf.log 2>&1 &
sleep 2
python3 ~/soybean_server.py > /tmp/atlas.log 2>&1 &
sleep 3

echo "=== All servers started ==="
echo "Atlas:    http://localhost:3000"
curl -s http://localhost:3000/health | python3 -m json.tool
curl -s http://localhost:3000/api/postgwas/health
echo ""
curl -s http://localhost:3000/api/ld/health
