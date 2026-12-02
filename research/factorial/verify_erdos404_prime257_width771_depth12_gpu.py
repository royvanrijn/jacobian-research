"""Replay the C++ verifier's exact affine point dump on an NVIDIA GPU."""

import argparse
from array import array
from ctypes import (
    CDLL, addressof, byref, c_char_p, c_int, c_size_t, c_uint, c_uint64,
    c_void_p, create_string_buffer,
)
from pathlib import Path
from sys import byteorder
from time import perf_counter

KERNEL = Path(__file__).with_name('verify_erdos404_prime257_width771_depth12.cu')
PRIME = 257
BLOCK_SIZE = 256


def checked(result):
    if result:
        raise RuntimeError(f'CUDA driver or compiler status {result}')


def compiled_module(nvrtc, driver, architecture):
    source = KERNEL.read_bytes()
    prog = c_void_p()
    checked(nvrtc.nvrtcCreateProgram(byref(prog), c_char_p(source), b'checker.cu', 0, None, None))
    options = (c_char_p*2)(f'--gpu-architecture={architecture}'.encode(), b'--std=c++17')
    status = nvrtc.nvrtcCompileProgram(prog, len(options), options)
    if status:
        size = c_size_t()
        checked(nvrtc.nvrtcGetProgramLogSize(prog, byref(size)))
        log = create_string_buffer(size.value)
        checked(nvrtc.nvrtcGetProgramLog(prog, log))
        raise RuntimeError(log.value.decode())
    size = c_size_t()
    checked(nvrtc.nvrtcGetCUBINSize(prog, byref(size)))
    cubin = create_string_buffer(size.value)
    checked(nvrtc.nvrtcGetCUBIN(prog, cubin))
    checked(nvrtc.nvrtcDestroyProgram(byref(prog)))
    module = c_void_p()
    checked(driver.cuModuleLoadData(byref(module), cubin))
    return module


def allocate(driver, length):
    ptr = c_uint64()
    checked(driver.cuMemAlloc_v2(byref(ptr), c_size_t(length)))
    return ptr


def upload(driver, data):
    length = data.itemsize * len(data)
    ptr = allocate(driver, length)
    checked(driver.cuMemcpyHtoD_v2(ptr, c_void_p(data.buffer_info()[0]), c_size_t(length)))
    return ptr


def function(driver, module, name):
    kernel = c_void_p()
    checked(driver.cuModuleGetFunction(byref(kernel), module, name))
    return kernel


def launch(driver, kernel, grid, actual_args):
    x, y = grid
    args = (c_void_p*len(actual_args))(*(addressof(t) for t in actual_args))
    checked(driver.cuLaunchKernel(kernel, x, y, 1, BLOCK_SIZE, 1, 1, 0, c_void_p(), args, None))


def affine_input(path):
    modulus = PRIME**3
    data = array('I')
    data.frombytes(path.read_bytes())
    if data.itemsize != 4:
        raise ValueError('Expected 32-bit unsigned integers')
    if byteorder == 'big':
        data.byteswap()
    n = data[0]
    points = data[1:1+2*n]
    prefix = array('I', [0])
    rotations = array('I')
    pos = 1+2*n
    if n == 0 or any(a >= modulus or b >= PRIME**2 for a, b in zip(points[::2], points[1::2])):
        raise ValueError('Affine point outside the upper group')
    for _ in range(PRIME):
        size = data[pos]
        values = data[pos+1:pos+1+size]
        if len(values) != size or any(value >= modulus for value in values):
            raise ValueError('Correction shift outside the upper group')
        for value in values:
            start = modulus-value if value else 0
            rotations.extend(divmod(start, 64))
        prefix.append(prefix[-1]+size)
        pos += 1+size
    if pos != len(data):
        raise ValueError('Malformed affine input')
    return n, points, prefix, rotations


def replay(args):
    low, high = args.start, args.stop
    if not 0 <= low < high <= PRIME**2:
        raise ValueError('Parameter range outside p^2')
    nvrtc = CDLL(args.nvrtc)
    driver = CDLL(args.driver)
    checked(driver.cuInit(0))
    ctx = c_void_p()
    checked(driver.cuCtxCreate_v2(byref(ctx), 0, 0))
    module = compiled_module(nvrtc, driver, args.architecture)
    kernel_scatter = function(driver, module, b'scatter')
    kernel_check = function(driver, module, b'check')
    version = c_int()
    major, minor = c_int(), c_int()
    checked(driver.cuDriverGetVersion(byref(version)))
    checked(nvrtc.nvrtcVersion(byref(major), byref(minor)))
    print(f'CUDA driver API {version.value}, NVRTC {major.value}.{minor.value}, {args.architecture}')

    words = (PRIME**3+63)//64
    n, points, prefix, rotations = affine_input(args.points)
    gpu_points = upload(driver, points)
    gpu_rotations = upload(driver, rotations)
    gpu_prefix = upload(driver, prefix)
    raw_words = 2*words+1
    gpu_support = allocate(driver, raw_words*8)
    gpu_results = allocate(driver, PRIME**2*8)
    checked(driver.cuMemsetD32_v2(gpu_results, 0, c_size_t(2*PRIME**2)))
    start = perf_counter()
    for u in range(low,high):
        checked(driver.cuMemsetD32Async(gpu_support, 0, c_size_t(2*raw_words), c_void_p()))
        launch(driver, kernel_scatter, ((n+BLOCK_SIZE-1)//BLOCK_SIZE, 1),
               (gpu_support, gpu_points, c_uint(n), c_uint(u)))
        launch(driver, kernel_check, ((words+BLOCK_SIZE-1)//BLOCK_SIZE, PRIME),
               (gpu_support, gpu_rotations, gpu_prefix, gpu_results, c_uint(u)))
        if (u-low+1)%64 == 0:
            checked(driver.cuCtxSynchronize())
            if (u-low+1)%1024 == 0:
                print(f'Completed {u-low+1} in {perf_counter()-start:.3f}s', flush=True)
    checked(driver.cuCtxSynchronize())
    out = array('Q', [0])*PRIME**2
    checked(driver.cuMemcpyDtoH_v2(c_void_p(out.buffer_info()[0]), gpu_results, c_size_t(PRIME**2*8)))
    print(f'Checked {high-low} parameters in {perf_counter()-start:.3f}s')
    for u in range(low,high):
        if out[u]:
            print(f'{u}: {out[u]} holes')
    holes = sum(out)
    total = (high-low)*PRIME**4
    print(f'{total-holes}/{total} parameter-target pairs covered')
    checked(driver.cuCtxDestroy_v2(ctx))
    return bool(holes)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('points', type=Path)
    parser.add_argument('start', type=int)
    parser.add_argument('stop', type=int)
    parser.add_argument('--nvrtc', required=True)
    parser.add_argument('--architecture', required=True)
    parser.add_argument('--driver', default='libcuda.so.1')
    raise SystemExit(replay(parser.parse_args()))
