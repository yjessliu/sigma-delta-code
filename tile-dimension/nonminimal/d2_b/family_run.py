import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__))); sys.dont_write_bytecode=True
from family_check import run
subs=[("1111222","21"),("111112222","21"),("11111122222","21")]
for s in subs: run(s,K=int(sys.argv[1]))
