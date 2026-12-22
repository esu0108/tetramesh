#pragma once
// Reference to a callable, as std::function_ref of C++26. The callable must outlive it.

#include <type_traits>
#include <utility>

namespace tetramesh::support
{
    template <class Signature>
    class function_ref;

    template <class R, class... Args>
    class function_ref<R( Args... )>
    {
    public:
        function_ref() noexcept = default;

        template <class F, class = std::enable_if_t<!std::is_same_v<std::remove_cvref_t<F>, function_ref> &&
                                                    std::is_invocable_r_v<R, F&, Args...>>>
        function_ref( F&& f ) noexcept
            : m_object( const_cast<void*>( static_cast<const void*>( std::addressof( f ) ) ) ),
              m_call(
                  []( void* o, Args... args ) -> R
                  {
                      return ( *static_cast<std::remove_reference_t<F>*>( o ) )( std::forward<Args>( args )... );
                  } )
        {
        }

        R operator()( Args... args ) const { return m_call( m_object, std::forward<Args>( args )... ); }
        explicit operator bool() const noexcept { return m_call != nullptr; }

    private:
        void* m_object = nullptr;
        R ( *m_call )( void*, Args... ) = nullptr;
    };
} // namespace tetramesh::support
