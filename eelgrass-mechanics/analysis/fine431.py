import matched429 as m
m.part=int(m.sys.argv[1])
tasks=[(i,j,k,2) for i in range(m.part,178,16) for j in [2,3] for k in [.5,2]]
m.save(tasks,431)
