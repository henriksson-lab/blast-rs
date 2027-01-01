"""On macOS LMDB makes two named semaphores for each lock file and leaves them if the program aborts; the system has room for 10000.
rmtree(d) removes those named in the lock files of a test's own folder, then the folder. usage: semaphores.py FOLDER...: only the semaphores"""
import sys,os,re,shutil,ctypes
LC=ctypes.CDLL(None,use_errno=True); LC.sem_unlink.argtypes=[ctypes.c_char_p]
def clean(d):
    n=0
    for p,_,fs in os.walk(d):
        for f in fs:
            q=os.path.join(p,f)
            if f.endswith('-lock') and os.path.isfile(q) and not os.path.islink(q):
                with open(q,'rb') as h: b=h.read(4096)
                for x in re.findall(rb'(/MDB[rw][0-9A-Za-z!#$%&()*+;<=>?@^_`{|}~-]{10})\0',b): n+=LC.sem_unlink(x)==0
    return n
def rmtree(d): clean(d); shutil.rmtree(d)
if __name__=='__main__': print(sum(map(clean,sys.argv[1:])),'semaphores removed')
