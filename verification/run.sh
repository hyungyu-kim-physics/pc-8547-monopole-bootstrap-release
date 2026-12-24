set -eu
cd "$(dirname "$0")/../certificates"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
case "$1" in
primary) cd work; python -IS exact.py extend.json; python -B -S band.py extend.json 0;;
fourier) cd work; python -IS independent.py extend.json; python -B -S band.py extend.json 1;;
prior) cd prior/work; python -B verify5.py base checks;;
prior1) cd prior/work; python -IS exact.py witness19_1.085_1.06038.json;;
prior2) cd prior/work; python -IS independent.py witness19_1.085_1.06038.json;;
nine) cd prior/work; python -B verify5.py primal;;
positive) cd work/primal; for f in P11.json P11a.json P13.json P13a.json;do python -B check.py $f; done;python -B robust.py;;
alternate) cd work/primal;python -B alt.py P11.json;python -B multi.py P13.json P13a.json P11a.json;;
signed) cd work;python -B verify6.py shape signed;cd signed; python -B bench.py scalar7_200.json;;
*) exit 2;;
esac
echo "SUCCESS $1"
