/* measure DECK PROGRAM CPU: run PROGRAM in this directory with the file DECK
   as its standard input, on one processor (CPU, or -1 for any), and print the
   time in seconds, the peak memory in kB and the exit status.

   Linux counts the memory of the process that starts a program as memory of
   the program, so this must be small: tools/limits.py cannot do it itself. */
#define _GNU_SOURCE
#include <fcntl.h>
#include <sched.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

int main(int argc, char **argv)
{
    struct timespec a, b;
    struct rusage use;
    int status;

    if (argc != 4)
        return 2;
    if (atoi(argv[3]) >= 0) {
        cpu_set_t one;
        CPU_ZERO(&one);
        CPU_SET(atoi(argv[3]), &one);
        sched_setaffinity(0, sizeof one, &one);
    }
    clock_gettime(CLOCK_MONOTONIC, &a);
    pid_t child = fork();
    if (child == 0) {
        int in = open(argv[1], O_RDONLY), out = open("/dev/null", O_WRONLY);
        if (in < 0 || out < 0)
            _exit(127);
        dup2(in, 0);
        dup2(out, 1);
        dup2(out, 2);
        if (in > 2)
            close(in);
        if (out > 2)
            close(out);
        execl(argv[2], argv[2], (char *)0);
        _exit(127);
    }
    if (child < 0 || wait4(child, &status, 0, &use) != child)
        return 2;
    clock_gettime(CLOCK_MONOTONIC, &b);
    printf("%.6f %ld %d\n", (double)(b.tv_sec - a.tv_sec) + 1e-9 * (double)(b.tv_nsec - a.tv_nsec), use.ru_maxrss,
           WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status));
    return 0;
}
