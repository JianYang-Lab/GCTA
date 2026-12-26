// Test-only MTLCopyAllDevices interposer for linalg.metal.device_pool.
// Linked as a shared library (like gcta_test_metal_omp_probe) so dyld's
// __DATA,__interpose section rebinds MTLCopyAllDevices references from the main
// executable. While simulated_device_count is positive on the calling thread,
// MTLCopyAllDevices returns that many simulated entries wrapping the captured
// physical devices (cycling when the host has fewer physical GPUs), each with a
// distinct -name label so device_id -> entry mapping is directly observable.
// Unarmed threads and unarmed calls reach the original Metal.framework entry
// point through dyld's replacee_ slot without recursion. Production code and
// environment variables are unchanged.

#include <Foundation/Foundation.h>
#include <Metal/Metal.h>

@interface MetalPoolSimDevice : NSProxy {
  @public
    id<MTLDevice> real_device_;
    NSString* label_;
}
+ (instancetype)proxyWithDevice:(id<MTLDevice>)device label:(NSString*)label;
@end

@implementation MetalPoolSimDevice

+ (instancetype)proxyWithDevice:(id<MTLDevice>)device label:(NSString*)label {
    MetalPoolSimDevice* proxy = (MetalPoolSimDevice*)[self alloc];
    proxy->real_device_ = device;
    proxy->label_ = label;
    return proxy;
}

- (NSString*)name {
    return label_;
}

- (BOOL)conformsToProtocol:(Protocol*)protocol {
    return protocol == @protocol(MTLDevice) || [super conformsToProtocol:protocol];
}

- (NSMethodSignature*)methodSignatureForSelector:(SEL)selector {
    return [(NSObject*)real_device_ methodSignatureForSelector:selector];
}

- (void)forwardInvocation:(NSInvocation*)invocation {
    [invocation invokeWithTarget:real_device_];
}

@end

namespace {

constexpr int MAX_SIMULATED_DEVICES = 8;

typedef NSArray<id<MTLDevice>>* (*CopyAllDevicesFn)() NS_RETURNS_RETAINED;

struct InterposeEntry {
    const void* replacement_;
    const void* replacee_;
};

NSArray<id<MTLDevice>>* interpose_copy_all_devices() NS_RETURNS_RETAINED;

__attribute__((used)) static InterposeEntry interpose_entry __attribute__((section("__DATA,__interpose"))) = {
    reinterpret_cast<const void*>(&interpose_copy_all_devices),
    reinterpret_cast<const void*>(&MTLCopyAllDevices),
};

__strong id<MTLDevice> real_devices[MAX_SIMULATED_DEVICES] = {nil, nil, nil, nil, nil, nil, nil, nil};
int real_device_count = 0;
thread_local int simulated_device_count = 0;

NSArray<id<MTLDevice>>* interpose_copy_all_devices() {
    const int count = simulated_device_count;
    if (count <= 0 || real_device_count == 0) {
        CopyAllDevicesFn original = reinterpret_cast<CopyAllDevicesFn>(const_cast<void*>(interpose_entry.replacee_));
        return original();
    }
    __strong id<MTLDevice> simulated[MAX_SIMULATED_DEVICES] = {nil, nil, nil, nil, nil, nil, nil, nil};
    const int num_simulated = count < MAX_SIMULATED_DEVICES ? count : MAX_SIMULATED_DEVICES;
    for (int idx = 0; idx < num_simulated; ++idx) {
        id<MTLDevice> physical = real_devices[idx % real_device_count];
        NSString* label = [NSString stringWithFormat:@"MetalPoolSimDevice-%d", idx];
        simulated[idx] = (id<MTLDevice>)[MetalPoolSimDevice proxyWithDevice:physical label:label];
    }
    return [[NSArray alloc] initWithObjects:simulated count:static_cast<NSUInteger>(num_simulated)];
}

} // namespace

extern "C" int metal_pool_probe_init() {
    CopyAllDevicesFn original = reinterpret_cast<CopyAllDevicesFn>(const_cast<void*>(interpose_entry.replacee_));
    NSArray<id<MTLDevice>>* devices = original();
    const NSUInteger count = devices != nil ? [devices count] : 0;
    const NSUInteger limit = static_cast<NSUInteger>(MAX_SIMULATED_DEVICES);
    real_device_count = static_cast<int>(count < limit ? count : limit);
    for (int idx = 0; idx < real_device_count; ++idx) {
        real_devices[idx] = [devices objectAtIndex:static_cast<NSUInteger>(idx)];
    }
    return real_device_count;
}

extern "C" void metal_pool_probe_set_simulated_count(int count) {
    simulated_device_count = count;
}

extern "C" Class metal_pool_probe_real_device_class(int index) {
    if (real_device_count == 0) return Nil;
    const int wrapped = ((index % real_device_count) + real_device_count) % real_device_count;
    return [real_devices[wrapped] class];
}
