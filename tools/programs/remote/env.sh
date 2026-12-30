# The programs find the server of server.py by these variables: only servers that are given here are used, none of NCBI's.
# usage: env.sh <port> <case> <side> command...
port=$1; case=$2; side=$3; shift 3
export CONN_LBSMD_DISABLE=1 CONN_DISPD_DISABLE=1 CONN_LOCAL_ENABLE=1 NCBI_DONT_USE_NCBIRC=1 BLAST_USAGE_REPORT=false
export BLAST4_CONN_LOCAL_SERVER_1="HTTP 127.0.0.1:$port /$case/$side/blast4.cgi"
exec "$@"
