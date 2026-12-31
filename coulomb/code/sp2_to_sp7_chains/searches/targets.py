"""Target series through t^28: the nodes T_3 and T_4 at zero flux (closed formula) and the regular orbit (6) of sp(3), all without charges.   writes T2.txt T3.txt T4.txt sp3_6.txt"""
def ser(num,den,K=28):
    s=[1]+[0]*K
    for d in den:
        for i in range(d,K+1): s[i]+=s[i-d]
    for d in num:
        for i in range(K,d-1,-1): s[i]-=s[i-d]
    return s
for k in (2,3,4): open('T%d.txt'%k,'w').write('T%d '%k+' '.join(map(str,ser([4*j for j in range(k,2*k)],[4*i-2 for i in range(1,k+1) for _ in range(3)])))+'\n')
open('sp3_6.txt','w').write('sp3_6 '+' '.join(map(str,ser([4,8,12],[2]*21)))+'\n')
