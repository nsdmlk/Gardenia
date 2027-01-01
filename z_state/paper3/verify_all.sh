set -eu
export PYTHONDONTWRITEBYTECODE=1
for dir in 06-window 07-feedback 08-diagnostics 09-two-probes 10-three-probes 11-minimax 12-gap; do
  echo "$dir"
  (
    cd "$dir"
    if [ -f previous.py ] && [ "$dir" != 12-gap ]; then python3 previous.py >/dev/null; fi
    case "$dir" in
      06*) python3 certificate.py ;;
      07*) python3 certificate.py ;;
      08*|09*) python3 bounds.py ;;
      10*) python3 check.py ;;
      11*) python3 constants.py && python3 optimize.py ;;
      12*) sh verify.sh ;;
    esac
  )
done
