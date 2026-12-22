#pragma once

#include <tetramesh/error.hpp>

#include <cassert>
#include <exception>
#include <type_traits>
#include <utility>
#include <variant>

namespace tetramesh
{
    class bad_result_access : public std::exception
    {
    public:
        // Inside the class, `error` is the member function.
        using error_type = tetramesh::error;

        explicit bad_result_access( error_type e ) : m_error( std::move( e ) ) {}
        [[nodiscard]] const char* what() const noexcept override { return "tetramesh::result holds an error"; }
        [[nodiscard]] const error_type& error() const noexcept { return m_error; }

    private:
        error_type m_error;
    };

    /// A value or an error, like std::expected of C++23. value() throws bad_result_access
    /// without a value; operator*, operator-> and error() only assert.
    template <class T>
    class [[nodiscard]] result
    {
    public:
        using value_type = T;
        // Inside the class, `error` is the member function.
        using error_type = tetramesh::error;

        static_assert( !std::is_same_v<T, error_type>, "result<error> is ambiguous" );

        result( T value ) : m_storage( std::in_place_index<0>, std::move( value ) ) {}
        result( error_type err ) : m_storage( std::in_place_index<1>, std::move( err ) ) {}

        [[nodiscard]] bool has_value() const noexcept { return m_storage.index() == 0; }
        explicit operator bool() const noexcept { return has_value(); }

        [[nodiscard]] T& value() &
        {
            check();
            return std::get<0>( m_storage );
        }
        [[nodiscard]] const T& value() const&
        {
            check();
            return std::get<0>( m_storage );
        }
        [[nodiscard]] T&& value() &&
        {
            check();
            return std::get<0>( std::move( m_storage ) );
        }

        [[nodiscard]] T& operator*() & noexcept
        {
            assert( has_value() );
            return *std::get_if<0>( &m_storage );
        }
        [[nodiscard]] const T& operator*() const& noexcept
        {
            assert( has_value() );
            return *std::get_if<0>( &m_storage );
        }
        [[nodiscard]] T&& operator*() && noexcept
        {
            assert( has_value() );
            return std::move( *std::get_if<0>( &m_storage ) );
        }
        [[nodiscard]] T* operator->() noexcept
        {
            assert( has_value() );
            return std::get_if<0>( &m_storage );
        }
        [[nodiscard]] const T* operator->() const noexcept
        {
            assert( has_value() );
            return std::get_if<0>( &m_storage );
        }

        [[nodiscard]] const error_type& error() const& noexcept
        {
            assert( !has_value() );
            return *std::get_if<1>( &m_storage );
        }

    private:
        void check() const
        {
            if ( !has_value() ) throw bad_result_access( std::get<1>( m_storage ) );
        }

        std::variant<T, error_type> m_storage;
    };

    template <>
    class [[nodiscard]] result<void>
    {
    public:
        using value_type = void;
        using error_type = tetramesh::error;

        result() = default;
        result( error_type err ) : m_error( std::move( err ) ), m_ok( false ) {}

        [[nodiscard]] bool has_value() const noexcept { return m_ok; }
        explicit operator bool() const noexcept { return m_ok; }
        [[nodiscard]] const error_type& error() const& noexcept
        {
            assert( !m_ok );
            return m_error;
        }

    private:
        error_type m_error{};
        bool m_ok{ true };
    };
} // namespace tetramesh
