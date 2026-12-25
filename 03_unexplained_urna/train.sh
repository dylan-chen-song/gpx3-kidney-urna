set -e
python src/train.py prepare >logs/prep
python src/train.py C1 E1 H1 C4 >logs/train1 & a=$!
python src/train.py C2 E2 H2 E4 >logs/train2 & b=$!
python src/train.py C3 E3 W1 >logs/train3 & c=$!
wait "$a";wait "$b";wait "$c"
