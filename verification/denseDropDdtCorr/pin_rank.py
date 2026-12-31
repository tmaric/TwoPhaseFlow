"""Launch a solver on one distinct CPU per local OpenMPI rank, single-node jobs."""
import os
import sys


def target_cpu(cpu_list, rank, count):
    if count < 1 or len(cpu_list) != count or len(set(cpu_list)) != count:
        raise ValueError(f"Expected {count} distinct allocated CPUs, got {cpu_list}")
    if not 0 <= rank < count:
        raise ValueError(f"Invalid local rank {rank}")
    return cpu_list[rank]


if __name__ == "__main__":
    n = int(os.environ["SLURM_NTASKS"])
    if sys.argv[1:] == ["--list"]:
        cores = sorted(os.sched_getaffinity(0))
        target_cpu(cores, 0, n)
        print(",".join(map(str, cores)))
    else:
        if int(os.environ["OMPI_COMM_WORLD_LOCAL_SIZE"]) != n:
            sys.exit("This launcher requires all ranks on one node")
        local = int(os.environ["OMPI_COMM_WORLD_LOCAL_RANK"])
        cpu = target_cpu(list(map(int, sys.argv[1].split(","))), local, n)
        if cpu not in os.sched_getaffinity(0):
            sys.exit(f"Rank {local} cannot use allocated CPU {cpu}")
        os.sched_setaffinity(0, {cpu})
        if os.sched_getaffinity(0) != {cpu}:
            sys.exit(f"Failed to bind rank {local} to CPU {cpu}")
        os.execv(sys.argv[2], sys.argv[2:])
