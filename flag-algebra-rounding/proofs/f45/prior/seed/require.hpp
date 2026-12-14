#pragma once
#include <stdexcept>
inline void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
