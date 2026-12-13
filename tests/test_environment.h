#pragma once

#include "prodart_env/prodart_env.h"

#include <array>
#include <csignal>
#include <stdexcept>

namespace pd2_test {

inline void require_environment() {
    static const bool initialized = [] {
        // The PD2 singleton installs CLI signal handlers. Restore Catch2's handlers
        // so test failures keep their normal diagnostics.
        struct sigaction segv{};
        struct sigaction interrupt{};
        if (sigaction(SIGSEGV, nullptr, &segv) || sigaction(SIGINT, nullptr, &interrupt)) {
            throw std::runtime_error("Cannot read test signal handlers");
        }
        auto* env = PRODART::ENV::prodart_env::Instance();
        sigaction(SIGSEGV, &segv, nullptr);
        sigaction(SIGINT, &interrupt, nullptr);
        char program[] = "pd2-tests";
        char database_option[] = "--database";
        char database[] = "database";
        char seed_option[] = "--random_seed";
        char seed[] = "12345";
        std::array<char*, 6> arguments{{program, database_option, database, seed_option, seed, nullptr}};
        return env->is_command_line_parsed() || env->init(5, arguments.data());
    }();
    if (!initialized) {
        throw std::runtime_error("Cannot initialise PD2 with the public test database");
    }
}

}
