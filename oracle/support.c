/* The core takes locks through the toolkit's connect library. The oracle runs
 * with no lock installed (MT_LOCK == NULL), so these must never be reached. */
#include <stdlib.h>
#include <connect/ncbi_core.h>
extern MT_LOCK MT_LOCK_Delete(MT_LOCK lk) { if (lk) abort(); return 0; }
extern int MT_LOCK_DoInternal(MT_LOCK lk, EMT_Lock how) { (void)lk; (void)how; abort(); }
